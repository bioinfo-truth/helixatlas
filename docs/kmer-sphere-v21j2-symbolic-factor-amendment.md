# V21j2 symbolic-factor remediation amendment

V21j's frozen targeted run failed because the implementation expanded a local
factor into the Cartesian product of every coordinate occurrence of every
specific sphere edge. Four predefined tandem-repeat resource units crossed the
4,096-map limit. The coordinate carrier itself remained compact (maximum 3,700
stored nodes, edges, and transition classes), so raising the map limit would
attack the wrong layer.

V21j2 is an outcome-informed implementation remediation, not an independent
validation. It keeps the exact V21j panel, paired-link consensus, transition
rules, gates, source-genome experimental unit, and stopping rule. The only
algorithmic change is:

- retain each local factor as a symbolic set of required sphere edges;
- while streaming the coordinate DAG, accumulate a bit mask of factor edges
  actually traversed;
- accept local E0 only when the complete mask reaches the exit;
- let late-bound paired opinions add coordinate pathlet requirements to that
  same traversal.

This removes pre-assignment of factor edges to coordinates. It does not add a
path, relax support, let a bridge interior count as evidence, expose mate
identity during E0 construction, or materialize a complete path set.

The V21j failure result remains immutable. V21j2 will be run once after unit
fixtures pass and reported under a separate contract and result file.
