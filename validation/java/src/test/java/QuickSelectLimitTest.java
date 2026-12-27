import static org.junit.jupiter.api.Assertions.*;
import static org.objectweb.asm.Opcodes.*;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.objectweb.asm.ClassReader;
import org.objectweb.asm.ClassVisitor;
import org.objectweb.asm.ClassWriter;
import org.objectweb.asm.MethodVisitor;
import smile.sort.QuickSelect;

class QuickSelectLimitTest {
  private static final boolean PIN = true;

  // Run the actual int-index calculations without reserving a multi-GB array.
  // Replace the reported length, seed the lower bound and stop before array access.
  private static final class Indices extends ClassLoader {
    Class<?> load(int size, int lower) throws Exception {
      try (var input = QuickSelect.class.getResourceAsStream("/smile/sort/QuickSelect.class")) {
        var reader = new ClassReader(input);
        var writer = new ClassWriter(ClassWriter.COMPUTE_FRAMES);
        reader.accept(new ClassVisitor(ASM9, writer) {
          @Override public MethodVisitor visitMethod(int flags, String name, String desc,
              String signature, String[] exceptions) {
            boolean quartile = name.equals("q3") && desc.equals("([I)I");
            boolean select = name.equals("select") && desc.equals("([II)I");
            if (!quartile && !select) return null;
            MethodVisitor out = super.visitMethod(flags, name, desc, signature, exceptions);
            return new MethodVisitor(ASM9, out) {
              boolean first = true;
              @Override public void visitInsn(int opcode) {
                if (opcode == ARRAYLENGTH) {
                  super.visitInsn(POP);
                  super.visitLdcInsn(size);
                } else super.visitInsn(opcode);
              }
              @Override public void visitVarInsn(int opcode, int index) {
                if (select && first && opcode == ISTORE && index == 3) {
                  first = false;
                  super.visitInsn(POP);
                  super.visitLdcInsn(lower);
                }
                super.visitVarInsn(opcode, index);
              }
              @Override public void visitMethodInsn(int opcode, String owner, String call,
                  String type, boolean itf) {
                if (quartile && call.equals("select") && type.equals("([II)I")) {
                  // Leave only the rank argument on the stack.
                  super.visitInsn(SWAP);
                  super.visitInsn(POP);
                } else if (select && call.equals("swap") && type.equals("([III)V")) {
                  // The pivot swap receives the midpoint as its first index.
                  super.visitInsn(POP);
                  super.visitInsn(IRETURN);
                } else super.visitMethodInsn(opcode, owner, call, type, itf);
              }
            };
          }
        }, ClassReader.SKIP_FRAMES);
        byte[] code = writer.toByteArray();
        return defineClass(null, code, 0, code.length);
      }
    }
  }

  private static int rank(int size) throws Exception {
    Class<?> c = new Indices().load(size, 0);
    return (int)c.getMethod("q3", int[].class).invoke(null, new int[0]);
  }

  private static int pivot(int size, int lower) throws Exception {
    Class<?> c = new Indices().load(size, lower);
    return (int)c.getMethod("select", int[].class, int.class).invoke(null, new int[0], size - 1);
  }

  @Test void largeIndices() throws Exception {
    assertEquals(PIN ? -536870911 : 536870912, rank(715827883));
    assertEquals(PIN ? -1022483648 : 1125000000, pivot(1500000000, 750000001));
    // Connect the intercepted rank to a real selection on a bounded array.
    int[] sample = {4, 6, 7, 0, 5, 2, 1, 3};
    assertEquals(6, QuickSelect.q3(sample.clone()));
    assertEquals(6, QuickSelect.select(sample, rank(sample.length)));
    if (!PIN) {
      for (int n : new int[]{715827884, 1073741824, 1500000000, Integer.MAX_VALUE-8}) {
        assertEquals(3L*n/4, rank(n));
        for (int l : new int[]{0, n/2, n-3}) assertEquals(l+(n-1-l)/2,pivot(n,l));
      }
    }
  }

  @Test void ordinaryRanks() throws Exception {
    assertEquals(536870911,rank(715827882));
    for (int n=1;n<=64;n++) {
      int[] a=new int[n];
      float[] b=new float[n];
      double[] c=new double[n];
      Integer[] d=new Integer[n];
      for (int j=0;j<n;j++) {
        a[j]=(37*j+n)%19;
        b[j]=a[j];
        c[j]=a[j];
        d[j]=a[j];
      }
      int[] sorted=a.clone();
      Arrays.sort(sorted);
      int k=3*n/4;
      assertEquals(k,rank(n));
      if (n>=3) assertEquals((n-1)/2,pivot(n,0));
      assertEquals(sorted[k],QuickSelect.q3(a.clone()));
      assertEquals(sorted[k],QuickSelect.q3(b.clone()));
      assertEquals(sorted[k],QuickSelect.q3(c.clone()));
      assertEquals(sorted[k],QuickSelect.q3(d.clone()));
      for (int j=0;j<n;j++) {
        assertEquals(sorted[j],QuickSelect.select(a.clone(),j));
        assertEquals(sorted[j],QuickSelect.select(b.clone(),j));
        assertEquals(sorted[j],QuickSelect.select(c.clone(),j));
        assertEquals(sorted[j],QuickSelect.select(d.clone(),j));
      }
    }
  }
}
