# Constrained relaxation protocol

Use all 1,802 development trees from the [whole field](ccd-field.md)
study and both insertion orders. Use all seven terms at the MMFF94
defaults. Omit the same five coordinate-incomplete inputs. Rebuild
from the original coordinates for each of three masks. Leave all
atoms free, fix all heavy atoms or fix all atoms. Use the public
default minimizer with its unchanged iteration budget.

Require finite coordinates, energies and gradients, exact retention
of each frozen coordinate and no increase in recomputed energy.
Require the public molecule to equal the final state on success or
the original molecule on failure. Check that the all-fixed case
preserves energy and reports success. Record every other return code.
Keep the status separate from stationarity. Small relative movement
can end a minimization before its gradient threshold is met.

Independently recompute initial and final MMFF94 energies in RDKit
2025.09.3 at the actual returned coordinates, including failures.
Use a nonbonded threshold of 100 and check the diameter stays below
100 Å. Use an absolute difference of at most 1e−7 kcal/mol at each
endpoint. Report the maximum free Cartesian component of the RDKit
gradient and test a downhill step of 1e−5 Å along its normalized
negative projection onto the free coordinates when nonzero. Record
decreases above 1e−6 kcal/mol as a diagnostic. Compare successful
final energies across atom orders at the same 1e−7 kcal/mol bound
and retain differences. Different local minima are possible.
No best-of selection or claim of global optimality. Replay each
build with assertions on and off and require byte equality.
