package com.actelion.research.chem.conf;

/** Test-only access to a local profile. No singleton or resource setup. */
public final class TorsionProfileAccess {
  private final TorsionInfo info;

  public TorsionProfileAccess(
      int symmetry, short[] angles, short[][] ranges, short[] frequencies, byte[] bins) {
    info = new TorsionInfo(symmetry);
    info.angle = angles;
    info.range = ranges;
    info.frequency = frequencies;
    info.binSize = bins;
  }

  public TorsionProfileAccess(TorsionProfileAccess source) {
    info = new TorsionInfo(source.info);
  }

  public short[] angles() {
    return info.get360DegreeAngles();
  }

  public short[][] ranges() {
    return info.get360DegreeRanges();
  }

  public short[] frequencies() {
    return info.get360DegreeFrequencies();
  }

  public byte[] bins() {
    return info.get72BinCounts();
  }

  public void merge(int span) {
    info.mergeTorsions(span);
  }
}
