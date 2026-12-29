# Neural regression, learning and model copies

[NeuralLearningTest](../validation/java/src/test/java/NeuralLearningTest.java)
covers the bundled Smile scalar regressor and its OCL wrapper. Fixed weights are
written through the public layer matrices. Each row ends with a bias coefficient.
The last layer is linear. The activation setting controls the hidden layers.

## Independent numerical checks

- Forward calculations use explicit affine formulas and the Java exponential
  and hyperbolic tangent functions. A 2e−15 budget permits rounding in the
  alternate sigmoid expression for tanh and in the linear combination.
- For input 2, two hidden preactivations are exactly zero. Sigmoid gives
  value ½ and derivative ¼. Tanh gives value 0 and derivative 1. With output
  residual 1 and observation weight 2, the weighted half-squared loss is 1.
  The chain rule gives exact binary updates for both hidden units and the
  linear readout at learning rate ⅛.
- For a separate 2→2→2→1 network, all 15 weights and biases are compared
  with derivatives of an independently written scalar loss. Centered
  differences at steps 2⁻¹⁷ and 2⁻¹⁸ check convergence. On the unit-scale
  fixture, h² and machine precision divided by h are each below 1e−10.
  The 2e−9 budget permits accumulation through both hidden layers.
- A single zero input at unit learning rate and zero momentum overwrites
  the random bias with the target 3 within one floating-point step. Two
  identical inputs with target −1 at half rate then give zero. The wrapper
  checks use equality of batch and scalar predictions after fitting. With
  no hidden units the output at zero is the midpoint of the values at ±1.
  Neither check relies on an initialization seed or a shuffle order.

The constructor reports momentum 0.0001 and weight decay 0.9 even though the
setter limits decay to 0.1. Trainer settings are applied separately. The
constructor values are observations. No scientific default change is proposed.

## Ownership and continuation

[NeuralCopyTest](../validation/java/src/test/java/NeuralCopyTest.java)
uses a linear model with coefficients (1, −2) and bias ½. At input (2, 1)
the initial prediction is ½. With target 1½, weight 2, momentum ½ and learning
rate ⅛, the first increments are (¼, ⅛, ⅛). Decay 1/16 multiplies the two
updated feature weights by 127/128. An exact zero residual on the next step
isolates the retained momentum. The copied and restored models retain that
state and learn independently of their source.

**smilenn-001** is under review. The pin binds copied layers to their source
network. A prediction on the source changes the bytes of the untouched copy.
A serialization hook also sees the source itself by object identity. Saving
only the fourth successive clone writes five networks. Constructing layers
on the copy reduces this to one. No clone call was identified in the wrapper.

An old twice-cloned fixture loaded on the corrected build still contained
three models. Updating those ancestors left the restored prediction unchanged.
Saving the restored object again retained all three. Cloning once on the
corrected build before saving produced a stream with one network. The pin
also read the new stream correctly. Network and layer serialization IDs
remained 1. Only locally generated fixtures were deserialized.

## Focused verification

JUnit Console passed 8/8 twice on 8b796f0e and 8/8 each on 2026.12.2,
4a80692d and union29. The corrected ownership expectation failed on the pin,
comparison parent and union29. The Java 8 isolated correction passed 2/2.
All 14 combined checks including RegressionSettingsTest passed. Eight
deliberately wrong expectations were rejected. The draft example changed
from false to true on the isolated and combined builds.

A separate sweep repeated the trainer and wrapper checks with Smile seeds
1 through 1024. At each seed a 2→3→1 model for each activation learned
from (½, −1), was cloned and received a second weighted update. Predictions
before and after that update, weighted errors and source predictions matched
between the pin and corrected combined build across all 2,048 models.
