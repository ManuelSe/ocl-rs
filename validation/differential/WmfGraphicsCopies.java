import com.actelion.research.gui.wmf.*;
import java.awt.*;
import java.awt.image.BufferedImage;
import java.util.Objects;
import java.util.Random;

/** Compare logical WMF commands with the state of independently copied AWT contexts. */
class WmfGraphicsCopies extends WMF {
  private int originX, originY;
  private Color ink;
  private Rectangle deviceClip;

  @Override
  public void setWindowOrg(int x, int y) {
    super.setWindowOrg(x, y);
    originX = x;
    originY = y;
  }

  @Override
  public void setTextColor(Color c) {
    super.setTextColor(c);
    ink = c;
  }

  @Override
  public void setClipRgn() {
    super.setClipRgn();
    deviceClip = null;
  }

  @Override
  public void intersectClipRect(int x, int y, int right, int bottom) {
    super.intersectClipRect(x, y, right, bottom);
    // Undo the adapter's extra unit at the right and bottom edges.
    Rectangle bounds = new Rectangle(x - originX, y - originY, right - x - 1, bottom - y - 1);
    deviceClip = deviceClip == null ? bounds : deviceClip.intersection(bounds);
  }

  public static void main(String[] args) {
    Random rng = new Random(715);
    int origins = 0, colors = 0, clips = 0, total = 0;
    for (int scenario = 0; scenario < 100; scenario++) {
      var file = new WmfGraphicsCopies();
      WMFGraphics[] writer = new WMFGraphics[3];
      writer[0] = new WMFGraphics(file, 300, 200, Color.BLACK, Color.WHITE);
      Graphics2D[] ref = new Graphics2D[3];
      ref[0] = new BufferedImage(300, 200, BufferedImage.TYPE_INT_RGB).createGraphics();
      ref[0].setColor(Color.BLACK);
      for (int k = 0; k < 3; k++) {
        if (k > 0) {
          writer[k] = (WMFGraphics) writer[k - 1].create();
          ref[k] = (Graphics2D) ref[k - 1].create();
        }
        writer[k].translate(2, 3);
        ref[k].translate(2, 3);
      }
      for (int j = 0; j < 30; j++) {
        int live = 3 - j / 10;
        int i = rng.nextInt(live), x = rng.nextInt(8) - 3, y = rng.nextInt(12) - 3;
        int action = rng.nextInt(4);
        Color color = action == 3 ? new Color(rng.nextInt(0xffffff)) : null;
        for (Graphics context : new Graphics[] {writer[i], ref[i]}) {
          switch (action) {
            case 0 -> context.setClip(x, y, 25, 35);
            case 1 -> context.setClip(null);
            case 2 -> context.translate(x, y);
            case 3 -> context.setColor(color);
          }
        }
        writer[i].drawString("N", 10, 15);
        var transform = ref[i].getTransform();
        if (file.originX == -transform.getTranslateX()
            && file.originY == -transform.getTranslateY()) origins++;
        if (file.ink.equals(ref[i].getColor())) colors++;
        Shape clip = ref[i].getClip();
        if (Objects.equals(
            file.deviceClip,
            clip == null ? null : transform.createTransformedShape(clip).getBounds())) clips++;
        total++;
        if (j % 10 == 9) {
          writer[live - 1].dispose();
          ref[live - 1].dispose();
        }
      }
    }
    System.out.printf("draws=%d origins=%d colors=%d clips=%d%n", total, origins, colors, clips);
  }
}
