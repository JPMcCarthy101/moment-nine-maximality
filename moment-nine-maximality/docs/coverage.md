# Coverage ledger

Manuscript/documentation: moment-nine-2026.12.09-r5. Unchanged computational source/data: moment-nine-2026.12.08-r4. See mathematical_code_correspondence.md for equations, input spaces and constructor functions.

| Degree | Parameters | Characters | Assertion |
|---|---|---|---|
|≤6|N≥6|all|McCarthy, Theorem 7.10 under strict classical inclusion|
|7|N≥7|0|Explicit positive polynomial identity|
|7|N≥7|1…6|Primitive seventh-root3×3 nonzero minor|
|7|N6|all|Realisability relation and specialised forms/minor|
|8|N≥8|1,3,5,7|Primitive eighth-root15×15 nonzero minor|
|8|N≥8|2,6 and4|Positive polynomial tails and exact finite initial lists|
|8|N6,7|nontrivial|Realisable-input quotient forms and augmented ranks|
|8|N≥6|0|After preceding exclusions, G/S/B closure forms|
|9|N≥38|all|Analytic decreasing rational bound|
|9|N37|all|Sharper rational boundary|
|9|N14…36|all|Full307-dimensional collision matrices|
|9|N11,12,13|all|Full307-dimensional four-leg matrices|
|9|N9,10|0…4 plus partners|Four-leg character forms|
|9|N8|1,2,4 plus partners|Four-leg forms with realisable input|
|9|N8|0,3,6|Combined eight-output forms|
|9|N7|all|Combined forms with both quotient constructions|
|9|N6|0,2,4,5,7|Initial local/endpoint exclusions|
|9|N6|1,3,6,8|Current-degree closure against already excluded output pairs|
|9 ancillary|N≥9|all single moment-coordinate orbits|106 orbit/character-order sign cases|
|N≤3|all degrees|all|Wang endpoint equality; classical fixed spaces|
|N4,5|all degrees|all|Known full maximality|

## Exact finite initial assignments at degree eight

The parameter below is x=N−8. Lists are printed exactly because one list need not be an interval. Their union, with multiplicity one, is checked against every integer below the tail start.

### Character 0

Tail x≥63. Finite records:

|Record (zero-based)|Parameters x|
|---|---|
|0|29, 30, 31, 32, 33, 34|
|1|26, 27, 28|
|2|35, 36, 37, 38|
|3|23, 24, 25|
|4|39, 40, 41|
|5|20, 21, 22|
|6|42, 43, 44|
|7|17, 18, 19|
|8|45, 46, 47|
|9|14, 15, 16|
|10|48, 49|
|11|11, 12, 13|
|12|50, 51, 52|
|13|8, 9, 10, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62|
|14|3, 4, 5, 6, 7|
|15|1, 2|
|16|0|

### Character 2

Tail x≥47. Finite records:

|Record (zero-based)|Parameters x|
|---|---|
|0|16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32|
|1|11, 12, 13, 14, 15|
|2|33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46|
|3|3, 4, 5, 6, 7, 8, 9|
|4|1, 2, 10|
|5|0|

### Character 4

Tail x≥60. Finite records:

|Record (zero-based)|Parameters x|
|---|---|
|0|17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46|
|1|9, 10, 11, 12, 13, 14, 15, 16|
|2|47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59|
|3|3, 4, 5, 6|
|4|2|
|5|7, 8|
|6|1|
|7|0|

## Ninth-degree data keys

**four_leg_weights.json**: 12, 13, 11.

**nine_character_weights.json**: 9/0, 9/1, 9/2, 9/3, 9/4, 10/0, 10/1, 10/2, 10/3, 10/4, 8/1, 8/2, 8/4, 6/0, 6/2, 8/0, 8/3, 7/0, 7/1, 7/2, 7/3, 7/4, 6/4.

**nine_endpoint_weights.json**: 8/0, 8/3, 7/0, 7/1, 7/2, 7/3, 7/4, 6/4.

**remaining_six.json**: 1, 3.

Both remaining_six keys are required. Every stage in the retained r4 execution completed with exit status 0; its complete stage output is in records/historical-r4/.
