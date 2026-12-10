#import "@local/report:0.1.0": *

#show: report.with(
  title: "mmom with a relative: which way and when",
  subtitle: "A scope for comparing each transfer with a second genome, and for dating transfers",
  abstract: [
    One genome shows that two compartments share a stretch of DNA, but not always which way it
    went: a match is symmetric, and mmom reads direction from genes, extent, mosaics, copies and
    junctions, so a stretch with no gene and no other mark stays unresolved. A relative's genome
    adds what one genome lacks, a before. If the relative has the nuclear site without the insert
    and the organelle stretch where it belongs, the nucleus received the DNA after the two species
    split. If it has both, the transfer is older than the split. A prototype on sycamore against
    field maple aligned only the 20 kb around each of sycamore's 4,041 nuclear events to field
    maple, in about a minute on four threads (eight times faster than aligning the whole genome,
    with the same answer for 95% of events). It gave 54% of the events' nuclear sites a state, no
    call contradicted a direction mmom had read from genes, and it resolved 69 of 705 gene-free
    nuclear–mitochondrial events. The same comparison dates transfers: the share of
    events whose site is empty in field maple falls from 0.91 at the lowest divergence to 0.02 at
    the highest, and crosses one half at about 0.05 substitutions per site, which is where the
    two species split on the events' own clock.
  ],
  toc: false,
)

#show figure.where(kind: table): set block(breakable: true)

= What one genome can't say

mmom gives each event a direction from five lines of evidence, all read from one genome. They
work where a stretch carries genes or a mark of its history, and say nothing where it carries
neither. In the six plants piloted so far, 6% to 25% of the events are unresolved for that
reason; some of these have a probable direction, because plastids almost never take up DNA,
but between a plant's nucleus and mitochondrion even that prior is missing. Nor can one genome say
when a transfer happened: the divergence between the two copies grows with time, but with no
point of reference it gives an order, not a date.

A relative supplies both. An insertion leaves the recipient's site changed and the donor's
unchanged. If a closely related species has the recipient's site without the insert, the
insertion happened after the two lineages split; if it has it, before. Doing this for both sides of
an event tells which side received the DNA, whatever genes it carries, and doing it for every event
marks the split on the scale of divergence.

= The test

For each event of genome A, the relative B is asked about two sites: the host stretch (the
nuclear locus of a NUMT or NUPT) and the other side's stretch (the organelle locus it matches). A
site's state in B comes from alignments of A to B. Anchors are alignments of at least 500 bases of
A on each side of the site, within 20 kb, on one sequence and strand of B. The nearest pair gives
the site's edges in B, and the site is then:

- *filled* when at least half of A's stretch aligns between them: B has it at the same place;
- *empty* when the edges lie within 100 bases plus a tenth of the stretch's length of each other
  and at most a fifth of the stretch aligns there: B has the site without it;
- *diverged* when the edges lie at least half the stretch's length apart but less than half of it
  aligns: B has something there that doesn't match (a decayed copy, or another insertion);
- *one* or *none* when only one side, or neither, has an anchor.

#figure(
  table(
    columns: 3,
    align: left,
    [Host site in B], [Other site in B], [Call],
    [empty], [filled], [the host received the DNA after the split (a NUMT or NUPT, for a nuclear host)],
    [filled], [empty], [the other side received it after the split (nuclear-in-mito, for a nuclear host)],
    [filled], [filled], [older than the split; this relative can't say which way],
    [anything else], [], [no call],
  ),
  caption: [What the two sites' states say.],
) <tab-calls>

An empty site is evidence of an insertion only if it is the precise pre-insertion state. A deletion
in B that happens to remove exactly A's insert and nothing else is unlikely, and the edges must
meet within 100 bases plus a tenth of the stretch's length. Even so, one relative cannot fully tell an
insertion in A from a loss in B; a second, more distant relative (an outgroup) can, because a
loss in B leaves the site filled in the outgroup.

= The prototype: sycamore against field maple

The first pair is sycamore (_Acer pseudoplatanus_, drAcePsed1.hap1.1, 1.26 Gb; a tetraploid) and
field maple (_A. campestre_, drAceCamp1.1, 566 Mb), both from ToL with their mitochondria and
plastids assembled. The mmom run of sycamore has 4,041 nuclear events that are not homology.
`bench/relative/` holds the scripts and tables.

== Making it fast

The first attempt placed each event's flanks (1 kb either side) and insert in field maple with
`mmat place`. It took 35 seconds, but settled only 11% of the sites: the flanks of plant NUPTs and
NUMTs are mostly transposons, so their best hit is any of many copies. Placing the pre-insertion
allele (the two flanks joined) and the junctions instead, as studies of transposon insertion
polymorphism do, did no better. Most events sit in transposon-rich, pericentromeric regions and
need anchors from further out. A whole-genome alignment (FastGA's method, `mmat align`) finds
those, and settled 54% of the sites, but took eight minutes. Aligning only the 20 kb windows
around the events (143 Mb, 11% of the genome) settled the same share in about a minute, with the
same state for 3,845 of the 4,041 events (95%). The organelles are aligned to the relative's
organelles separately, each in under half a second.

#figure(
  tsv-table(read("../bench/relative/results/acer_speed.tsv")),
  caption: [Ways of asking field maple about sycamore's 4,041 nuclear events, on four threads:
  wall and CPU seconds, peak memory, and how many events' nuclear sites came out empty or filled.],
) <tab-speed>

== Calls

No call contradicts a direction mmom read from genes (@tab-acer-calls). Of 1,575 NUPTs, 238 come
out as plastid to nucleus and none the other way; of 581 unresolved events with a probable NUPT,
77 are confirmed and none contradicted; NUMTs give 14 against none, and nuclear-in-mito events 14
against none. Of the 705 nuclear–mitochondrial events that one genome left unresolved with no
prior, 54 come out as NUMTs and 15 as nuclear DNA in the mitochondrion. The 41 NUPTs whose largest
piece lies in the mitochondrion are no exception: that piece is plastid DNA in the mitochondrion,
and the mitochondrion's empty site says it arrived there after the split. The one disagreement is
seven nuclear-in-mito events, called by the copies line, whose largest piece is plastid DNA and
whose nuclear site is empty: each is a young member of a nuclear family, and its site dates that
copy, not the transfer, which is why the relative line in the design leaves such events alone.

#figure(
  tsv-table(read("../bench/relative/results/acer_calls.tsv")),
  caption: [Sycamore's nuclear events by mmom's class and their other side's compartment (the
  largest piece): calls from field maple. `other_to_host`: the host received the DNA after the
  split; `host_to_other`: the other side did; `older`: both sites filled.],
) <tab-acer-calls>

Most events get no call, for two reasons. On the nuclear side, 45% of the sites are diverged
(26%) or anchored on one side only (18%), which is what transposon-rich neighbourhoods do over the
time since the split; 39% are filled and 15% empty. On the mitochondrial side, plant mitochondria rearrange, and the DNA they take up sits at
places where their order differs between species: only 14 of 885 nuclear-in-mito events have both
mitochondrial anchors. An animal's mitochondrion keeps its order, so there the organelle side
should anchor nearly always.

= How old

Each event's divergence (substitutions per site between its two copies, Jukes-Cantor) counts
the changes since the transfer on both copies. In plants the nuclear copy changes far faster than
the organelle one, so it measures time at the nuclear rate; in animals, at the mitochondrial
rate. mmom now writes it per event, with an `ages.tsv` histogram by class, and converts it to
years when given a rate (`--rate`).

The relative calibrates that clock without a rate. Events younger than the split have empty sites
in the relative, older ones filled sites, so the share of empty sites falls with divergence and
crosses one half at the split (@tab-acer-split). For sycamore against field maple that is at a divergence of
about 0.05. Field maple's aligned flanks differ from sycamore's by 0.070 (the median of FastGA's
divergence over alignments of at least 1 kb), which on a shared clock would put the split at
0.035: the inserts change about 1.4 times faster than the aligned flanks. Two effects make that
expected: the flanks that align are the conserved ones, and organelle DNA in the nucleus mutates
fast at methylated CpGs. Calibrating on the step itself avoids both. With a dated split $T$
(from a time-calibrated tree), an event of divergence $K$ is about $T K / K^*$ old, where $K^*$ is the
step; without one, $K / K^*$ is its age in units of the split.

#figure(
  tsv-table(read("../bench/relative/results/acer_split.tsv")),
  caption: [Sycamore's single-copy nuclear events with an empty or filled site in field maple,
  by divergence: the share empty falls through one half near 0.05.],
) <tab-acer-split>

The step is not sharp. About a tenth of the youngest events have filled sites, and a few of the
oldest have empty ones: the edge of an alignment can stop short of the insert or run past it, B
can have lost an old insert, and a site can be hit twice. A second relative at another distance
gives a second point on the clock and polarises losses.

= Design

The comparison belongs in `mmom scan`, as `--relative B.fa.gz` (repeatable), and as
`mmom relative RUN_DIR B.fa.gz` to add a relative to a finished run without scanning again. B's
compartments come from its headers, as A's do, or from `--relative-organelle`. The steps are those
of the prototype, inside the binary: windows around A's nuclear events, aligned to B with
`mmat::align` (FastGA's method, in memory), A's organelles aligned to B's, and each event's two sites
given a state. A sixth direction line, *relative*, votes for the donor when one site is empty and
the other filled, as the other lines do, so that agreement with genes or extent raises the grade and
disagreement makes it conflicting. It does not vote for events that belong to a nuclear repeat
family (the copies line's events, and copies of one event): each nuclear copy's site has its own
age, not the transfer's.

`events.tsv` gains, for each relative, the two sites' states and the call. A new
`relatives.tsv` gives each relative's settled share, its calls by class, the divergence of the
aligned flanks, and the step $K^*$ with its bootstrap interval; `ages.tsv` marks each relative's
step, and gives ages in units of the split, or in years when the split is dated
(`--relative B.fa.gz=12.5` for 12.5 million years).

Testing follows the simulator. `mmom simulate` would make both genomes from one assembly: transfers
planted before the split go into both, those after into A alone, and losses into B alone, so the
truth has every state. The gates are the share of sites settled, the calls' accuracy by kind, and
the step's position against the planted split. The real pairs are sycamore and field maple (done
here), carrot and parsnip (_Pastinaca sativa_, ToL), and an animal pair with known young NUMTs.

The cost is about a minute per relative on four threads for a genome of this size, beside the
two to eleven minutes of the scan itself (one thread); it grows with the relative's size and with the number
of events.

= Decisions

Four choices would shape the build:

+ The interface: `--relative` on `scan`, `mmom relative` for a finished run, or both
  (recommended: both, sharing the code).
+ The weight of the relative line: one line among six (recommended), or decisive when it speaks,
  since it is the only line that observes a before.
+ Ages in years: a split date given with each relative (recommended), a rate (`--rate`, as now), or
  ages only in units of the split.
+ The test pairs beyond the maples: carrot with parsnip, and which animal pair.

= As built

The build took the recommendations, with one step left for later. `mmom scan` takes
`--relative B.fa.gz` (repeatable), or `--relative B.fa.gz=MYA` with the split's date in millions of
years, and `mmom relative RUN_DIR B.fa.gz` adds a relative to a finished run. For that, every scan
keeps its slow steps' results in `state.tsv` (the search's alignments and the gene calls, exactly,
with the scan's arguments and a fingerprint of each compartment's sequences); `mmom relative` reads
the assembly again, checks it against the fingerprints, and runs the rest of the scan with the
relatives added, so its tables are those `scan --relative` writes, byte for byte (so the test
finds; on the two pairs below, all 12 tables the same). It saves the scan's own time, 40 to 90
seconds on these genomes on four threads, more on larger ones; the comparison itself stays. The relative is
one line among six, and several relatives vote as one line. Its calls and states go to a table of
their own, `relative.tsv` (one row per event and relative), not to `events.tsv`, so the latter
keeps one shape however many relatives are given; `relatives.tsv` has a row per relative. A dated
relative gives each event's age in years and, through the rate it implies, the ages of `ages.tsv`
when `--rate` is not given. In `ages.tsv` each relative's split is a bin edge, so no bin straddles
it, and each bin says on which side of each split it lies and gives its bounds in units of the
first relative's split.

Two changes came from testing. The split is fitted after the directions are given, and only over
events whose nucleus received the DNA: nuclear DNA in an organelle has its nuclear site filled in
the relative however young it is, and in a simulated pair it pulled the split to a third of its
planted place. And where an event's pieces lie in two organelles (a NUMT of mitochondrial DNA that
the plastid holds too), the other side tested is the largest piece in an organelle whose site is
filled, if there is one: the DNA was then somewhere at the split, so an empty nuclear site received
it after.

`mmom simulate --split-identity 95` makes a relative from the same assembly: half of each kind of
transfer is planted before the split (at or below 95% identity, so in both genomes), the rest after
it (in the first genome only), the relative may lose a share of the earlier copies, and it takes 3%
substitutions. On the test's fixture, ten transfers of each of five kinds, 49 of 50 get the right
call (`older`, or the planted donor and recipient), and the fiftieth, 296 bases from the start of
its sequence, has no left anchor and no call. The split falls at a divergence of 0.054 (0.043 to
0.064) against about 0.046 planted.

#figure(
  tsv-table(read("../bench/relative/results/mmom_pairs.tsv")),
  caption: [The pairs in mmom (4 threads; the plants' times from `scan --relative`, the mammals'
  from `mmom relative`): the nucleus's windows aligned, the nuclear sites
  empty or filled in the relative, the calls, the split on the events' clock with its 95%
  bootstrap interval and the events it was fitted to, and the seconds the relative added.],
) <tab-pairs>

On the maples, mmom repeats the prototype: of the 4,051 events the prototype tested (homology
left out), 3,924 have the same call, and the rest are a call against none, never a direction
reversed. The relative line directs 149 events that were unresolved (78 NUPT, 51 NUMT, 15
nuclear-in-mito, 5 NUMT+NUPT), raises 202 weak events to moderate and 38 moderate to strong, and
where it votes on an event the other lines had directed it names the same recipient, 241 times of
241. The share of empty nuclear sites falls from 0.87–0.94 below a divergence of 0.02 to 0.07 or
less past 0.1, and the fit puts the split at 0.043 (0.039 to 0.047). Carrot against parsnip is a deeper
split: only 401 of 2,822 nuclear sites settle, nearly every one empty up to a divergence of 0.15,
and the split falls at 0.25 (0.21 to 0.30) from 214 events, close to where divergence saturates,
so parsnip is near the limit of a useful relative for carrot. There the line directs 54 unresolved
events and agrees on the recipient 88 times of 88. In both pairs the only events where the
relative names another recipient than the other lines (14 and 1) belong to the copies line's
families, where it does not vote, as designed.

Two mammal pairs test the animal side, where NUMTs are few and the mitochondrial copy changes
fastest. Red squirrel against grey squirrel: the scan finds 102 events (94 NUMT), 91 of their
nuclear sites settle, and 7 of the 8 empty ones are all the settled NUMTs below a divergence of
0.15; the eighth, at 69% identity, was more likely lost in the grey squirrel. The split falls at 0.142
(0.105 to 0.157), about three times the anchors' differences, as a mitochondrial clock several
times the nuclear one would place it; the relative line agrees with the genes line 7 times of 7
and resolves one event. The youngest NUMT, 14.3 kb at 97.8% identity, is `unclear` in the grey
squirrel, which shows the limit of reading a site from flanks. Two sister pipistrelles settle all
28 sites but only 2 are empty, and a fit on two events gave a split with an interval two hundredfold
wide; mmom now places a split only with at least 5 empty and 5 filled sites.
