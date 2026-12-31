import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.gui.table.*;
import java.awt.*;
import java.awt.image.BufferedImage;
import java.util.Arrays;
import javax.swing.*;
import javax.swing.border.EmptyBorder;
import org.junit.jupiter.api.Test;

class ChemistryCellTest {
  private static final Dimension SIZE = new Dimension(260, 120);

  private static StereoMolecule molecule(String smiles) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    return parser.parseMolecule(smiles);
  }

  private static int[] pixels(ChemistryRenderPanel cell, boolean update) {
    var image = new BufferedImage(SIZE.width, SIZE.height, BufferedImage.TYPE_INT_RGB);
    Graphics2D g = image.createGraphics();
    try {
      g.setColor(Color.WHITE);
      g.fillRect(0, 0, SIZE.width, SIZE.height);
      if (update) cell.update(g);
      else cell.paintComponent(g);
    } finally {
      g.dispose();
    }
    return image.getRGB(0, 0, SIZE.width, SIZE.height, null, 0, SIZE.width);
  }

  private static long ink(int[] rgb) {
    return Arrays.stream(rgb).filter(c -> c != Color.WHITE.getRGB()).count();
  }

  private static long red(int[] rgb) {
    return Arrays.stream(rgb).filter(c -> (c >> 16 & 255) > (c >> 8 & 255) + 40).count();
  }

  private static ChemistryRenderPanel panel(Component c) {
    var cell = assertInstanceOf(ChemistryRenderPanel.class, c);
    cell.setSize(SIZE);
    cell.setBackground(Color.WHITE);
    cell.setForeground(Color.BLACK);
    return cell;
  }

  @Test
  void listAndTable() throws Exception {
    long[] disabledRed = {-1};
    SwingUtilities.invokeAndWait(() -> {
      var renderer = new ChemistryCellRenderer(SIZE);
      var list = new JList<>();
      var table = new JTable();
      var m = molecule("CCO");
      renderer.setAlternateRowBackground(true);
      Component first = renderer.getListCellRendererComponent(list, m, 0, false, false);
      assertEquals(SIZE, first.getPreferredSize());
      Color bg = UIManager.getColor("Table.background");
      assertEquals(bg, first.getBackground());
      var cell = panel(first);
      assertInstanceOf(EmptyBorder.class, cell.getBorder());
      assertEquals(new Insets(1, 1, 1, 1), cell.getInsets());
      assertTrue(red(pixels(cell, false)) > 0);
      table.setEnabled(false);
      assertSame(first, renderer.getTableCellRendererComponent(table, m, false, false, 1, 0));
      assertEquals(new Color((int)(bg.getRed() * .94f), (int)(bg.getGreen() * .94f),
          (int)(bg.getBlue() * .94f), bg.getAlpha()), first.getBackground());
      int[] gray = pixels(panel(cell), false);
      assertTrue(ink(gray) > 0);
      disabledRed[0] = red(gray);
      assertSame(first, renderer.getListCellRendererComponent(list, m, 1, true, true));
      assertEquals(UIManager.getColor("Table.selectionForeground"), first.getForeground());
      assertEquals(UIManager.getColor("Table.selectionBackground"), first.getBackground());
      assertEquals(UIManager.getBorder("Table.focusCellHighlightBorder"), cell.getBorder());
      assertTrue(red(pixels(panel(cell), false)) > 0);
    });
    assertEquals(0, disabledRed[0]);
  }

  @Test
  void reuse() throws Exception {
    SwingUtilities.invokeAndWait(() -> {
      var renderer = new ChemistryCellRenderer();
      var list = new JList<>();
      var m = molecule("CCO");
      String id = m.getIDCode();
      String code = id + " " + new Canonizer(m).getEncodedCoordinates();
      assertTrue(code.contains(" !"));
      var cell = panel(renderer.getListCellRendererComponent(list, m, 0, false, false));
      int[] simple = pixels(cell, false);
      assertTrue(ink(simple) > 0);
      for (Object value : new Object[]{id, code, id + "\n" + id}) {
        assertSame(cell, panel(renderer.getListCellRendererComponent(list, value, 0, false, false)));
        int[] painted = pixels(cell, false);
        assertTrue(red(painted) > 0);
        if (value.equals(id + "\n" + id)) assertTrue(red(painted) > red(simple));
      }
      var reaction = new Reaction();
      reaction.addReactant(molecule("CCO"));
      reaction.addProduct(molecule("CC=O"));
      for (Object value : new Object[]{reaction, ReactionEncoder.encode(reaction, false, ReactionEncoder.INCLUDE_DEFAULT)}) {
        assertSame(cell, panel(renderer.getListCellRendererComponent(list, value, 0, false, false)));
        assertTrue(ink(pixels(cell, false)) > ink(simple));
      }
      for (Object blank : new Object[]{"", null}) {
        panel(renderer.getListCellRendererComponent(list, m, 0, false, false));
        assertArrayEquals(simple, pixels(cell, false));
        panel(renderer.getListCellRendererComponent(list, blank, 0, false, false));
        assertEquals(0, ink(pixels(cell, false)));
      }
      renderer.setDisplayMode(AbstractDepictor.cDModeAtomNo);
      panel(renderer.getListCellRendererComponent(list, m, 0, false, false));
      int[] numbered = pixels(cell, false);
      assertFalse(Arrays.equals(simple, numbered));
      renderer.setTextSizeFactor(1.5);
      assertFalse(Arrays.equals(numbered, pixels(cell, false)));
      assertEquals(id, m.getIDCode());
    });
  }

  @Test
  @SuppressWarnings("deprecation")
  void foreground() throws Exception {
    SwingUtilities.invokeAndWait(() -> {
      var cell = new ChemistryRenderPanel();
      cell.setFocus(false);
      cell.setAlternateBackground(false);
      cell.setSelected(false);
      panel(cell);
      cell.setChemistry(molecule("COC"));
      cell.setDisplayMode(0);
      cell.setTextSizeFactor(1);
      int[] original = pixels(cell, false);
      assertTrue(red(original) > 0);
      cell.setOverruleForeground(Color.BLUE);
      int[] blue = pixels(cell, false);
      assertEquals(0, red(blue));
      assertTrue(ink(blue) > 0);
      cell.setOverruleForeground(Color.BLUE.getRGB());
      assertArrayEquals(blue, pixels(cell, true));
      cell.setOverruleForeground(null);
      assertArrayEquals(original, pixels(cell, true));
      cell.setSize(4, 4);
      assertEquals(0, ink(pixels(cell, true)));
    });
  }
}
