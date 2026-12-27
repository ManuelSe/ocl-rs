import static com.actelion.research.chem.descriptor.DescriptorConstants.*;
import static com.actelion.research.chem.descriptor.DescriptorHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.phesa.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class DescriptorRoutingTest {
  private static final boolean PIN = true;
  private static final DescriptorHandlerFactory TWO = DescriptorHandlerStandard2DFactory.getFactory();
  private static final DescriptorHandlerFactory FULL = DescriptorHandlerStandardFactory.getFactory();

  private static StereoMolecule molecule(String smiles) {
    return new SmilesParser().parseMolecule(smiles);
  }

  @Test
  void registry() {
    var primary = Set.of("FragFp", "PathFp", "AllFragFp", "SphereFp", "SkelSpheres",
        "OrgFunctions", "Flexophore", "RxnFP");
    var binary = Set.of("FragFp", "PathFp", "AllFragFp", "SphereFp", "SSSPathFp",
        "BinSkelSpheres", "FullFragSet");
    assertEquals(primary.size(), DESCRIPTOR_LIST.length);
    assertEquals(primary, new HashSet<>(Arrays.stream(DESCRIPTOR_LIST).map(d -> d.shortName).toList()));
    var seen = new HashSet<String>();
    for (var info : DESCRIPTOR_EXTENDED_LIST) {
      String key = info.shortName;
      seen.add(key);
      assertTrue(isDescriptorShortName(key));
      assertSame(info, getDescriptorInfo(key));
      assertEquals(info.name, shortNameToName(key));
      assertEquals(key, nameToShortName(info.name));
      int type = switch (key) {
        case "RxnFP" -> DESCRIPTOR_TYPE_REACTION;
        case "IntVec" -> DESCRIPTOR_TYPE_UNKNOWN;
        default -> DESCRIPTOR_TYPE_MOLECULE;
      };
      assertEquals(type, getDescriptorType(key));
      // RxnFP uses a biased reaction-center score despite its packed binary storage.
      assertEquals(binary.contains(key), isBinaryFingerprint(key));
    }
    assertTrue(seen.containsAll(primary));
    assertTrue(seen.containsAll(binary));
  }

  @Test
  void duplicate() {
    var names = new HashSet<String>();
    var repeats = new ArrayList<String>();
    for (var info : DESCRIPTOR_EXTENDED_LIST)
      if (!names.add(info.shortName)) repeats.add(info.shortName);
    assertTrue(names.contains("BinSkelSpheres"));
    assertSame(DESCRIPTOR_BINARY_SKELETONSPHERES, getDescriptorInfo("BinSkelSpheres"));
    assertEquals(PIN ? List.of("BinSkelSpheres") : List.of(), repeats);
  }

  @Test
  void unsupported() {
    for (String key : new String[] {null, "", "fragfp", "FragFp ", "missing", "FragmentFingerprint512"}) {
      assertNull(getDescriptorInfo(key));
      assertFalse(isDescriptorShortName(key));
      assertEquals(DESCRIPTOR_TYPE_UNKNOWN, getDescriptorType(key));
      assertFalse(isBinaryFingerprint(key));
      assertNull(shortNameToName(key));
      for (var factory : List.of(TWO, FULL)) {
        assertNull(factory.create(key));
        assertNull(factory.getDefaultDescriptorHandler(key));
      }
    }
    assertNull(nameToShortName(null));
    assertNull(nameToShortName("missing"));
    assertSame(DESCRIPTOR_Flexophore, getDescriptorInfo("PP3DMM2"));
    assertTrue(isDescriptorShortName("PP3DMM2"));
    assertEquals(DESCRIPTOR_TYPE_MOLECULE, getDescriptorType("PP3DMM2"));
    assertFalse(isBinaryFingerprint("PP3DMM2"));
    assertEquals("PP3DMM2 Similarity", getTagDescriptorSimilarity("PP3DMM2"));
  }

  private static void route(DescriptorHandlerFactory factory, String key, Class<?> handler) {
    var fresh = factory.create(key);
    var shared = factory.getDefaultDescriptorHandler(key);
    assertEquals(handler, fresh.getClass());
    assertEquals(handler, shared.getClass());
    assertNotSame(fresh, factory.create(key));
    assertNotSame(fresh, shared);
    assertSame(shared, factory.getDefaultDescriptorHandler(key));
    assertSame(getDescriptorInfo(key), fresh.getInfo());
    assertSame(shared.getInfo(), fresh.getInfo());
    assertEquals(fresh.getInfo().version, fresh.getVersion());
    assertEquals(fresh.getVersion(), shared.getVersion());
    String tag = key + " Similarity";
    assertEquals(tag, getTagDescriptorSimilarity(key));
    assertEquals(tag, getTagDescriptorSimilarity(shared));
    assertEquals(tag, getTagDescriptorSimilarity(fresh.getInfo()));
    assertEquals(tag, getTagDescriptorSimilarity((SimilarityCalculatorInfo) fresh.getInfo()));
  }

  @Test
  void standardHandlers() {
    assertSame(TWO, DescriptorHandlerStandard2DFactory.getFactory());
    assertSame(FULL, DescriptorHandlerStandardFactory.getFactory());
    for (var f : List.of(TWO, FULL)) {
      route(f, "FragFp", DescriptorHandlerLongFFP512.class);
      route(f, "PathFp", DescriptorHandlerLongPFP512.class);
      route(f, "AllFragFp", DescriptorHandlerAllFragmentsFP.class);
      route(f, "SphereFp", DescriptorHandlerLongCFP.class);
      route(f, "SkelSpheres", DescriptorHandlerSkeletonSpheres.class);
      route(f, "OrgFunctions", DescriptorHandlerFunctionalGroups.class);
      route(f, "RxnFP", DescriptorHandlerReactionFP.class);
    }
    for (String key : List.of("Flexophore", "PheSA", "PheSASingleConf")) {
      assertNull(TWO.create(key));
      assertNull(TWO.getDefaultDescriptorHandler(key));
    }
    route(FULL, "Flexophore", DescriptorHandlerFlexophore.class);
    route(FULL, "PheSA", DescriptorHandlerShape.class);
  }

  private static <T> T check(DescriptorHandler<T, StereoMolecule> h, String smiles) {
    var m = molecule(smiles);
    String id = m.getIDCode();
    T fromId = create(h, id);
    assertFalse(h.calculationFailed(fromId));
    assertTrue(Objects.deepEquals(fromId, h.createDescriptor(m)));
    String text = h.encode(fromId);
    assertTrue(Objects.deepEquals(fromId, h.decode(text)));
    assertTrue(Objects.deepEquals(fromId, h.decode(text.getBytes(StandardCharsets.US_ASCII))));
    assertEquals(1f, h.getSimilarity(fromId, h.decode(text)), 1e-6f);
    assertEquals(id, m.getIDCode());
    return fromId;
  }

  private static <T> void alternateOrder(DescriptorHandler<T, StereoMolecule> h) {
    assertTrue(Objects.deepEquals(check(h, "CCO"), check(h, "OCC")));
    assertTrue(Objects.deepEquals(check(h, "c1ccccc1"), check(h, "C1=CC=CC=C1")));
    assertFalse(Objects.deepEquals(check(h, "CCO"), check(h, "CC(=O)O")));
  }

  @Test
  void idcodeRoute() {
    alternateOrder(new DescriptorHandlerLongFFP512());
    alternateOrder(new DescriptorHandlerLongPFP512());
    alternateOrder(new DescriptorHandlerAllFragmentsFP());
    alternateOrder(new DescriptorHandlerLongCFP());
    alternateOrder(new DescriptorHandlerSkeletonSpheres());
    alternateOrder(new DescriptorHandlerFunctionalGroups());
  }

  @Test
  void functionalGroups() {
    var handler = new DescriptorHandlerFunctionalGroups();
    var ethanol = check(handler, "CCO");
    var propanol = check(handler, "CCCO");
    var diol = check(handler, "OCCO");
    var ether = check(handler, "COC");
    for (var a : List.of(ethanol, propanol, diol, ether)) assertEquals(1, a.length);
    assertEquals(1, ethanol[0][1]);
    assertArrayEquals(ethanol[0], propanol[0]);
    assertEquals(ethanol[0][0], diol[0][0]);
    assertEquals(2, diol[0][1]);
    assertNotEquals(ethanol[0][0], ether[0][0]);
  }

  @Test
  void dimensions() {
    for (String s : List.of("CCO", "c1ccccc1", "CC(=O)O")) {
      assertEquals(512, Long.SIZE * check(new DescriptorHandlerLongFFP512(), s).length);
      assertEquals(512, Long.SIZE * check(new DescriptorHandlerLongPFP512(), s).length);
      var sphere = check(new DescriptorHandlerLongCFP(), s);
      var ints = check(new DescriptorHandlerHashedCFp(), s);
      var all = check(new DescriptorHandlerAllFragmentsFP(), s);
      assertEquals(1024, Long.SIZE * sphere.length);
      assertEquals(1024, Integer.SIZE * ints.length);
      assertEquals(2048, Long.SIZE * all.length);
      for (int i = 0; i < sphere.length; i++)
        assertEquals(((long) ints[2 * i] << 32) | Integer.toUnsignedLong(ints[2 * i + 1]), sphere[i]);
      for (long[] fp : List.of(sphere, all)) {
        assertTrue(Arrays.stream(fp, 0, fp.length / 2).anyMatch(v -> v != 0));
        assertTrue(Arrays.stream(fp, fp.length / 2, fp.length).anyMatch(v -> v != 0));
      }
    }
  }

  @Test
  void widthLabels() {
    String[] keys = {"SphereFp", "AllFragFp"};
    String[] old = {"HashedSphericalFingerprint512", "AllFragments1024"};
    String[] correct = {"HashedSphericalFingerprint1024", "AllFragments2048"};
    for (int i = 0; i < keys.length; i++) {
      assertEquals(PIN ? old[i] : correct[i], shortNameToName(keys[i]));
      assertEquals(keys[i], nameToShortName(old[i]));
      assertEquals(PIN ? null : keys[i], nameToShortName(correct[i]));
    }
  }

  private static StereoMolecule ethanol() {
    var m = new StereoMolecule();
    int[] z = {6, 6, 8, 1, 1, 1, 1, 1, 1};
    double[][] xyz = {{0, 0, 0}, {1.5, 0, 0}, {2, 1.3, 0}, {-0.4, 1, 0}, {-0.4, -0.5, 0.9},
        {-0.4, -0.5, -0.9}, {1.9, -0.5, 0.9}, {1.9, -0.5, -0.9}, {3, 1.3, 0}};
    int[] parent = {-1, 0, 1, 0, 0, 0, 1, 1, 2};
    for (int i = 0; i < z.length; i++) {
      m.addAtom(z[i]);
      m.getAtomCoordinates(i).set(xyz[i][0], xyz[i][1], xyz[i][2]);
      if (i > 0) m.addBond(parent[i], i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static boolean rejectsPlanar(DescriptorHandlerShape h) {
    var flat = molecule("CCO");
    assertFalse(flat.is3D());
    return h.calculationFailed(h.createDescriptor(flat));
  }

  private static void singlePose(DescriptorHandlerShape h) {
    assertTrue(rejectsPlanar(h));
    var m = ethanol();
    String id = m.getIDCode();
    var input = h.createDescriptor(m);
    assertFalse(h.calculationFailed(input));
    var copy = h.decode(h.encode(input));
    for (var shape : List.of(input, copy)) {
      assertEquals(1, shape.getVolumes().size());
      assertEquals(9, shape.getMolecule().getAllAtoms());
      assertEquals(id, shape.getMolecule().getIDCode());
    }
    assertEquals(id, m.getIDCode());
  }

  @Test
  void factoryPoseControl() {
    var single = assertInstanceOf(DescriptorHandlerShapeOneConf.class, FULL.create("PheSASingleConf"));
    singlePose(single);
    singlePose(single.getThreadSafeCopy());
    assertFalse(rejectsPlanar((DescriptorHandlerShape) FULL.create("PheSA")));
  }

  @Test
  void defaultPose() {
    var h = (DescriptorHandlerShape) FULL.getDefaultDescriptorHandler("PheSASingleConf");
    assertSame(h, FULL.getDefaultDescriptorHandler("PheSASingleConf"));
    assertSame(h, DescriptorHandlerShapeOneConf.getDefaultInstance());
    assertEquals(PIN, h == FULL.getDefaultDescriptorHandler("PheSA"));
    assertEquals(!PIN, h instanceof DescriptorHandlerShapeOneConf);
    assertEquals(!PIN, rejectsPlanar(h));
    if (!PIN) {
      singlePose(h);
      singlePose(h.getThreadSafeCopy());
    }
  }
}
