package com.actelion.research.chem.mmp;

import java.io.IOException;

/** Test-only access to the pair writer's package constructor and molecule row fields. */
public final class MmpRecordsAccess {
  private MmpRecordsAccess() {}

  public static MMPairs writer() throws IOException {
    return new MMPairs();
  }

  public static String[] molecule(MMP.MoleculeIndex row) {
    return new String[] {
      String.valueOf(row.moleculeIndex),
      row.moleculeName,
      row.moleculeIDCode,
      row.moleculeIDCoord,
      row.moleculeData[0]
    };
  }
}
