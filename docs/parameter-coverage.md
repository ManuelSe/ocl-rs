# Regression parameter coverage

[RegressionParameterTest](../validation/java/src/test/java/RegressionParameterTest.java)
covers direct API calls that were previously exercised mainly through
[the regression container](regression-settings.md). Eight methods check
base name handling, model defaults and parameter replacement, PLS file
output, Box–Cox copies and ordering, predictions in the original units,
activation names, manual ε-SVR settings and Java serialization.

## Controls

* A name with spaces, delimiters, a backslash, a tab, Unicode and a line
  break is recovered from text. The name and property table of a copied
  configuration survive edits to the copy. Clearing a returned header
  cannot remove fields from the next header.
* The Gaussian process wrapper is rebound to a second configuration.
  The setter and decoder must then update the latter alone. Default
  constructors for several wrappers set the system property
  `smile.threads`. Its previous value is restored in a finally block.
* PLS file content is read with `java.util.Properties`. Comments and
  timestamps are ignored. Factor counts of 1, 5 and 17 must survive.
  Invalid numeric input must fail. Box–Cox copies retain factors,
  centering and signed exponents. An exponent change breaks a tie.
  A lower factor count takes precedence over the larger exponent.
* At λ = 1/2 the response (x+1)² maps to 2x for the positive inputs.
  A one-factor model must return 36, 6.25, 9 and 36 at x = 5, 1.5,
  2 and 5. The duplicate checks row order. The existing absolute
  allowance of 1e−12 covers small floating-point errors in the fit
  and inverse transformation. Returning the transformed matrix instead
  fails the first batch assertion.
* Both activation tokens are tested in both directions, including
  rejection of unknown names. No network training is required.
  Neural and Gaussian settings are compared only for identical
  configurations. Their current comparison methods return zero
  regardless of the settings. Ordering of unlike objects remains open.
* ε-SVR solver tolerance and tube width are checked separately.
  The Java serialization control mutates four originals after saving
  them, then recovers the earlier values from the byte stream. These
  are same-build comparisons. The property file checks are separate.

## The nu constructor

[SvmNuConstructorTest](../validation/java/src/test/java/SvmNuConstructorTest.java)
compares the public one-argument constructor with construction followed
by `setNu`. The constructor selects the C-SVC classification defaults.
Initialization rejects the type before reaching the setter for every
tested value (0.1, 0.25, 0.5 and 1). The parameter class accepts only
ε-SVR through its typed setter and constructor.

The narrow proposal delegates to the default constructor before
setting `nu`. Calling the public setter remains a workaround. The
intended role of the overload is uncertain. It has no in-tree caller,
the helper for ν-SVR is separate, and the wrapper rejects that mode.
A caller expecting ν-SVR could misinterpret a successful construction.
The proposal documents this restriction. No new solver mode or scientific
default is introduced.

| Observation with 0.25 and 0.75 | Pin via setter | Proposed constructor alone | With persistence correction |
| --- | --- | --- | --- |
| Direct, raw and copied settings | Supplied | Supplied | Supplied |
| String and file read into fresh defaults | 0.5 | 0.5 | Supplied |
| After automatic tuning | 0.5 | 0.5 | 0.5 |

The degree sentinel −1 triggers replacement of the parameter object
when fitting. The analytical calculator starts from fresh ε-SVR settings.
The stored field can influence parameter comparison but has no role
in the ε-SVR objective. In a manual linear fit at x = ±1, y = ±2,
C = 10 and p = 0.5, the [minimum-norm line](regression-settings.md)
has slope 1.5 and intercept zero. Both values of `nu` leave predictions
at −1.5 and 1.5, and at 4.5 for x = 3. C-SVC and ν-SVR constructor
inputs remain rejected.

## Verification

The pin, release fca222ead, draft parent 4a80692d9, upstream 46b34fc38,
persistence proposal b32fb086a and integrated e0b0a8848 were checked
before and after the constructor edit. Assertions were enabled and
disabled, with the pin run twice. The eight ordinary checks and the
paired control passed throughout. The corrected constructor expectation
failed before the edit and passed afterwards. This is local engineering
evidence. The older parameter persistence and response-unit findings
retain their own tests and dispositions.
