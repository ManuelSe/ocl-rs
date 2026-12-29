package com.actelion.research.chem.io.pdb.parser;

import java.text.ParseException;
import java.util.List;

// Test-only access to the five package-private parse entry points.
public final class SectionAccess {
  private SectionAccess() {}

  public static void read(HetNameParser p, List<String> lines, int at) {
    p.parse(lines, at);
  }

  public static void read(HetSynonymParser p, List<String> lines, int at) throws ParseException {
    p.parse(lines, at);
  }

  public static void read(FormulaParser p, List<String> lines, int at) throws ParseException {
    p.parse(lines, at);
  }

  public static void read(SiteParser p, List<String> lines, int at) throws ParseException {
    p.parse(lines, at);
  }

  public static void read(RemarkParser p, List<String> lines, int at) throws ParseException {
    p.parse(lines, at);
  }
}
