# RDQ20-MF author reference

The six files listed in [the source manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/rdq20-reference-source.json)
are unchanged from `FrancescoRegazzoni/cardiac-activation` revision
`26f05df28891df7b3c69f16bb136cdced6b63c4d`, under the included MIT license.
They provide the independent local active-stress reference used in the
[native electromechanics assessment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/native-electromechanics-assessment.md).

The development builder copies only those verified files. It replaces the
constructor JSON reader and preserves every numerical model function exactly.
The author model uses seconds, µM calcium, µm sarcomere length and kPa tension;
the slab audit converts the native case's ms, mM and MPa explicitly. These files
are research verification inputs and are not a medical application.
