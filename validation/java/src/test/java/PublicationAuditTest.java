import static org.junit.jupiter.api.Assertions.*;
import static org.objectweb.asm.Opcodes.*;

import com.actelion.research.chem.descriptor.DescriptorEncoder;
import java.lang.reflect.InvocationTargetException;
import java.nio.charset.StandardCharsets;
import org.junit.jupiter.api.Test;
import org.objectweb.asm.ClassReader;
import org.objectweb.asm.ClassVisitor;
import org.objectweb.asm.ClassWriter;
import org.objectweb.asm.MethodVisitor;

class PublicationAuditTest {
  @Test
  void initializedTables() {
    // Each alphabet character encodes its zero-based position.
    String alphabet = "0123456789@ABCDEFGHIJKLMNOPQRSTUVWXYZ_abcdefghijklmnopqrstuvwxyz";
    var expected = new byte[64];
    for (int i = 0; i < 64; i++) expected[i] = (byte) i;
    var first = new DescriptorEncoder();
    var second = new DescriptorEncoder();
    assertArrayEquals(expected, first.decodeCounts(alphabet));
    assertArrayEquals(alphabet.getBytes(StandardCharsets.US_ASCII), second.encodeCounts(expected));
    assertArrayEquals(new byte[] {0, 0, 63, 63}, second.decodeCounts("!:"));
    assertArrayEquals(new byte[] {9}, first.decodeCounts("9"));
  }

  private static final class Isolated extends ClassLoader {
    Isolated() {
      super(null);
    }

    Class<?> encoder() throws Exception {
      var source = DescriptorEncoder.class;
      String owner = source.getName().replace('.', '/');
      try (var stream = source.getResourceAsStream("/" + owner + ".class")) {
        var reader = new ClassReader(stream);
        var writer = new ClassWriter(reader, ClassWriter.COMPUTE_MAXS);
        reader.accept(
            new ClassVisitor(ASM9, writer) {
              @Override
              public MethodVisitor visitMethod(
                  int flags,
                  String name,
                  String descriptor,
                  String signature,
                  String[] exceptions) {
                MethodVisitor out =
                    super.visitMethod(flags, name, descriptor, signature, exceptions);
                if (!name.equals("<init>")) return out;
                return new MethodVisitor(ASM9, out) {
                  @Override
                  public void visitFieldInsn(int op, String type, String field, String desc) {
                    // Replay the reader at the same point as the unmodified-JAR watchpoint.
                    // No second constructor can run inside a class initializer on another thread.
                    if (op == PUTSTATIC && type.equals(owner) && field.equals("sDecodeMultiple")) {
                      mv.visitTypeInsn(NEW, owner);
                      mv.visitInsn(DUP);
                      mv.visitMethodInsn(INVOKESPECIAL, owner, "<init>", "()V", false);
                      mv.visitLdcInsn("9");
                      mv.visitMethodInsn(
                          INVOKEVIRTUAL, owner, "decodeCounts", "(Ljava/lang/String;)[B", false);
                      mv.visitInsn(POP);
                    }
                    super.visitFieldInsn(op, type, field, desc);
                  }
                };
              }
            },
            0);
        byte[] code = writer.toByteArray();
        return defineClass(source.getName(), code, 0, code.length);
      }
    }
  }

  @Test
  void firstReader() throws Exception {
    assertArrayEquals(new byte[] {9}, new DescriptorEncoder().decodeCounts("9"));
    var ctor = new Isolated().encoder().getConstructor();
    var failure = assertThrows(InvocationTargetException.class, ctor::newInstance);
    var cause = assertInstanceOf(NullPointerException.class, failure.getCause());
    assertEquals("decodeDuplicateBytes", cause.getStackTrace()[0].getMethodName());
  }
}
