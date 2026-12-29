# Diversity selection

DiversityRankingTest checks the first selection. For two disjoint singleton features
and their union, only the union has positive similarity to both other rows.
All 16,256 ordered pairs in two words are tested. The reference collapses distinct
bits at positions 31 through 63 in the same word through signed integer shifts.
The diversity-001 candidate also initializes the feature width before incorporating
existing rows. Both batch and incremental setup are exercised at every bit position,
including subsequent additions that overwrite the first candidate on the pin.
Warm reuse and resetting to an empty set are separate controls.

For 20 small structures the OCL long FFP512 vectors are inputs. Selection is
checked independently using intersections and cardinalities from BitSet.
Of 1,140 triples, 718 have a unique best summed cosine similarity separated
by more than 1e-6. The reference misses 396 of those first choices. The isolated
and combined corrections miss none. This comparison does not validate fingerprint
generation, tie breaking or later partial sorts.
