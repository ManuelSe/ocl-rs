package com.actelion.research.chem.reaction;

import com.actelion.research.chem.SSSearcher;
import com.actelion.research.chem.StereoMolecule;

/** Test-only access to the package-private return type of CommonSubGraphHelper.getMCS. */
public final class OverlapResultAccess {
  private final CommonSubGraphHelper.Result result;

  private OverlapResultAccess(CommonSubGraphHelper.Result result) {
    this.result = result;
  }

  public static OverlapResultAccess find(Reaction reaction) {
    var match = CommonSubGraphHelper.getMCS(reaction, null, new SSSearcher());
    return match == null ? null : new OverlapResultAccess(match);
  }

  public OverlapResultAccess(StereoMolecule molecule, int reactant, int product) {
    this(new CommonSubGraphHelper.Result(molecule, reactant, product));
  }

  public StereoMolecule molecule() {
    return result.getMolecule();
  }

  public int reactant() {
    return result.getReactant();
  }

  public int product() {
    return result.getProduct();
  }

  public void molecule(StereoMolecule molecule) {
    result.setMolecule(molecule);
  }

  public void reactant(int index) {
    result.setReactant(index);
  }

  public void product(int index) {
    result.setProduct(index);
  }

  @Override
  public String toString() {
    return result.toString();
  }
}
