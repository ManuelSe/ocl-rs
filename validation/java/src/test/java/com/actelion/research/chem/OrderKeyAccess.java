package com.actelion.research.chem;

public final class OrderKeyAccess {
  private final TautomerHelper.BondOrders orders;

  public OrderKeyAccess(TautomerHelper h, StereoMolecule m) {
    orders = h.new BondOrders(m);
  }

  public void edit(int position, int order) {
    orders.setBond(position, order);
  }

  public int compare(OrderKeyAccess other) {
    return orders.compareTo(other.orders);
  }

  public void restore(StereoMolecule target) {
    orders.copyToTautomer(target);
  }
}
