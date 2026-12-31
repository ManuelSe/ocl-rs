# Headless chemistry cells

[ChemistryCellTest](../validation/java/src/test/java/ChemistryCellTest.java)
exercises the Swing table and list adapters on the event dispatch
thread with the same panel reused across records. Comparisons use a
white canvas, fixed cell size and local rendering in the same JVM.
No pixel hash, font file or platform-specific image is taken as an
independent scientific reference.

- A two-carbon alcohol must contribute oxygen-coloured ink. A disabled
  table must retain visible ink but lose the red component. Switching
  back to an enabled list must restore colour.
- Table selection, focus insets, alternate-row darkening and preferred
  size are checked separately from the drawing. Darkening truncates
  each colour channel after multiplication by 0.94.
- The adapter receives molecules, IDCodes, coordinate suffixes beginning
  with the reaction separator, newline-separated structures, reactions
  and encoded reactions. Two alcohols must show more red ink than one.
  Reaction cells must draw more ink than the single alcohol.
- Null and empty strings must clear the reused surface. Numbering and
  text scaling must each change the rendering. Integer and Color
  foreground overrides must agree across direct paint and update.
  Clearing the override restores the original pixels. A cell too small
  for its insets and padding must draw no structure.

The three tests passed with assertions on and off at the pin, upstream
46b34fc3 and the combined proposal tree 18becf9a. Removing the disabled
colour override failed the red-channel assertion. These checks concern
the depiction adapter. Native display, clipboard and drag interaction
remain outside the headless experiment.
