# Reaction classification

ReactionClassifierTest checks both classify overloads and
getClassificationResult. It runs classification in a new JVM in a JUnit
temporary directory. The child runs against the same library as the parent.
During coverage it appends to the same execution file. No user file is used
as a sentinel. The early database-type error in the fresh-instance control
precedes any output.

## Independent expectations

- Replacing bromine with hydroxyl on a mapped methyl carbon changes the
  substituent. Oxidation of methanol to formaldehyde and reduction of ethene
  to ethane change bond order in opposite directions. Each has one reaction
  unit. S, X and RA are observed Java names for these three examples.
  Unchanged methane supplies the no-change case.
- A classification must leave unrelated files intact. Compare a sentinel
  and a directory named errout.txt. The debug writer truncates the first
  and the unconditional close fails for the second (reaction-006).
- Reusing a classifier after success must agree with a new instance when
  the next call fails. A requested database index for an ordinary Reaction
  returns 28 and a threefold reactant map returns 2. In both cases the pin
  returns the last success from getClassificationResult (reaction-007).
- The fragment count occupies slot zero. Linear unmapped chains of 1, 63
  and 64 atoms must fit. With 65 and 66 atoms the declared limit should
  produce 11. Check each side against methane. On the pin every chain from
  64 through 66 reaches an invalid index (reaction-008).
- Mapping numbers identify pairs. Renaming the only pair does not change
  the substitution or permit changing the input labels. Test 1, 127, 255,
  256, 511, 512, 513, 999 and 32767. The pin throws from 512 onward
  (reaction-009). Use a fresh classifier for each label so that an early
  error is distinguishable from reaction-007.

The proposed upper bound is a policy choice. Canonizer writes the bit width
of a map number in four bits. Fifteen bits cover values through 32767.
Returning a new code 29 for 32768 and Integer.MAX_VALUE bounds allocation.
The error code requires upstream review. Classification of database indices,
exhaustive duplicate remapping and all reaction families remain open.
