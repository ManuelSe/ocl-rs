package smile.clustering;

import java.util.Arrays;
import smile.clustering.linkage.SingleLinkage;

/** Compare against a fresh all-pairs scan after each operation. */
public class PairSweep {
  static class Table extends SingleLinkage {
    final float[][] a = new float[4][4];
    Table(int code) {
      super(new double[4][4]);
      for (int i=1; i<4; ++i) for (int j=0; j<i; ++j) {
        set(i, j, value(code%3));
        code/=3;
      }
    }
    static float value(int x) { return new float[]{0.5f, 1.25f, 7.5f}[x]; }
    void set(int i, int j, float d) { a[i][j]=a[j][i]=d; }
    @Override public float d(int i, int j) { return a[i][j]; }
  }

  static final int[] pair = new int[2];
  static final int[] total = new int[6], badValue = new int[6], badPair = new int[6];

  static void check(FastPair f, Table t, int active, int op) {
    float min=Float.MAX_VALUE;
    for(int i=1;i<4;i++) for(int j=0;j<i;j++)
      if ((active & (1<<i))!=0 && (active & (1<<j))!=0)
        min=Math.min(min,t.a[i][j]);
    double got=f.getNearestPair(pair);
    int i=pair[0], j=pair[1];
    total[op]++;
    if (got!=min) badValue[op]++;
    if (i>=j || (active & (1<<i))==0 || (active & (1<<j))==0 || t.a[i][j]!=min)
      badPair[op]++;
  }

  static void run(int[] order, int code) {
    Table t=new Table(code);
    FastPair f=new FastPair(order.clone(),t);
    check(f,t,15,0);
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) {
      float before=t.a[i][j];
      for(int k=0;k<3;k++) {
        f=new FastPair(order.clone(),t);
        t.set(i,j,Table.value(k));
        f.updateDistance(i,j);
        check(f,t,15,1);
        t.set(i,j,before);
        f=new FastPair(order.clone(),t);
        t.set(i,j,Table.value(k));
        f.updatePoint(i);
        check(f,t,15,2);
        t.set(i,j,before);
      }
    }
    for(int start=0;start<4;start++) {
      f=new FastPair(order.clone(),t);
      int mask=15;
      for(int j=3;j>=start;--j) {
        f.remove(order[j]);
        mask^=1<<order[j];
        if(j>=2) check(f,t,mask,3);
      }
      for(int j=start;j<4;++j) {
        f.add(order[j]);
        mask|=1<<order[j];
        if(j>=1) check(f,t,mask,j==1?4:5);
      }
    }
  }

  static void permute(int[] order,int n) {
    if(n==4) {
      for (int code=0;code<729;++code) run(order,code);
      return;
    }
    for(int j=n;j<4;j++) {
      int p=order[n]; order[n]=order[j]; order[j]=p;
      permute(order,n+1);
      order[j]=order[n]; order[n]=p;
    }
  }

  public static void main(String[] args) {
    permute(new int[]{0,1,2,3},0);
    for (int[] values : new int[][]{total,badValue,badPair})
      System.out.println(Arrays.toString(values));
  }
}
