import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.gui.generic.GenericPolygon;
import com.actelion.research.gui.generic.GenericRectangle;
import org.junit.jupiter.api.Test;

class GenericGeometryTest {
  private static final boolean PIN = true;

  private static void shape(GenericRectangle r, int x, int y, int w, int h) {
    assertEquals(x,r.getX());
    assertEquals(y,r.getY());
    assertEquals(w,r.getWidth());
    assertEquals(h,r.getHeight());
    assertEquals(x + w/2.,r.getCenterX());
    assertEquals(y + h/2.,r.getCenterY());
  }

  @Test void boxes() {
    GenericRectangle base = new GenericRectangle();
    base.set(-1,-1,2,2);
    assertEquals("x:-1.0 y:-1.0 w:2.0 h:2.0",base.toString());
    for (int x=-4; x<=4; x++)
      for (int y=-4; y<=4; y++)
        for (int w=1; w<=4; w++)
          for (int h=1; h<=4; h++) {
            GenericRectangle r = new GenericRectangle(x,y,w,h);
            int left = Math.max(-1,x), right = Math.min(1,x+w);
            int top = Math.max(-1,y), bottom = Math.min(1,y+h);
            boolean overlap = left < right && top < bottom;
            assertEquals(overlap,base.intersects(r));
            assertEquals(overlap,r.intersects(base));
            assertEquals(left==x && right==x+w && top==y && bottom==y+h,base.contains(r));
            if (overlap) {
              shape(base.intersection(r),left,top,right-left,bottom-top);
              shape(r.intersection(base),left,top,right-left,bottom-top);
            } else {
              assertNull(base.intersection(r));
              assertNull(r.intersection(base));
            }
            int u = Math.min(-1,x), v = Math.min(-1,y);
            shape(base.union(r),u,v,Math.max(1,x+w)-u,Math.max(1,y+h)-v);
            shape(r,x,y,w,h);
          }
    shape(base,-1,-1,2,2);
    assertTrue(base.contains(1,1));
    assertFalse(base.contains(Math.nextUp(1.0),1));
  }

  private static void fill(GenericPolygon p) {
    for (int i=0; i<130; i++) p.addPoint(i,-i);
    assertEquals(130,p.getSize());
    for (int i=0; i<130; i++) {
      assertEquals(i,p.getX(i));
      assertEquals(-i,p.getY(i));
    }
    assertEquals(129,p.getX()[129]);
    assertEquals(-129,p.getY()[129]);
    p.removeLastPoint();
    assertEquals(129,p.getSize());
    p.clear();
    p.removeLastPoint();
    assertEquals(0,p.getSize());
    p.addPoint(-1,1);
    assertEquals(-1,p.getX(0));
  }

  @Test void emptyCapacity() {
    GenericPolygon p = new GenericPolygon(0);
    assertEquals(0,p.getSize());
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> p.addPoint(1,2));
      assertEquals(0,p.getSize());
    } else fill(p);
  }

  @Test void growth() {
    fill(new GenericPolygon());
    for (int size : new int[]{1,2,3,64,130}) fill(new GenericPolygon(size));
    assertThrows(NegativeArraySizeException.class, () -> new GenericPolygon(-1));
  }

  @Test void inside() {
    for (int direction : new int[]{-1,1}) {
      GenericPolygon p = new GenericPolygon(1);
      assertFalse(p.contains(0,0));
      p.addPoint(-2,-2);
      p.addPoint(direction*2,-direction*2);
      p.addPoint(2,2);
      p.addPoint(-direction*2,direction*2);
      for (int x=-4; x<=4; x++)
        for (int y=-4; y<=4; y++)
          assertEquals(x>=-2 && x<2 && y>=-2 && y<2,p.contains(x,y));
      p.clear();
      assertFalse(p.contains(0,0));
    }
  }
}
