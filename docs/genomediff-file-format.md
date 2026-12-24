The GenomeDiff file format describes mutational differences between a reference DNA
sequence and a sample. It may also include evidence from computational
analysis or experiments that supports mutations.

An example of a portion of a file:

    #=GENOME_DIFF 1.0
    DEL  61  11  NC_001416   139 1
    INS  62  12  NC_001416   14266   G
    SNP  63  13  NC_001416   20661   G
    INS  64  14  NC_001416   20835   C
    SNP  65  15  NC_001416   21714   A
    DEL  60  33,1    NC_001416   21738   5996
    SNP  66  35  NC_001416   31016   C
    ...
    MC   9       NC_001416   1   2   0   0   left_inside_cov=0   left_outside_cov=NA right_inside_cov=0  right_outside_cov=169
    RA   11      NC_001416   139 0   G   .   frequency=1 new_cov=34/40   quality=309.0   ref_cov=0/0 tot_cov=34/40
    JC   2       NC_001416   5491    1   NC_001416   30255   1   0   alignment_overlap=4 coverage_minus=8    coverage_plus=0 flanking_left=35    flanking_right=35   key=NC_001416__5491__1__NC_001416__30251__1__4____35__35__0__0  max_left=30 max_left_minus=30   max_left_plus=0 max_min_left=0  max_min_left_minus=0    max_min_left_plus=0 max_min_right=11    max_min_right_minus=11  max_min_right_plus=0    max_right=11    max_right_minus=11  max_right_plus=0    min_overlap_score=44    pos_hash_score=7    reject=NJ,COV   side_1_annotate_key=gene    side_1_overlap=4    side_1_redundant=0  side_2_annotate_key=gene    side_2_overlap=0    side_2_redundant=0  total_non_overlap_reads=8   total_reads=8
    JC   3       NC_001416   13180   1   NC_001416   13218   1   0   alignment_overlap=4 coverage_minus=1    coverage_plus=0 flanking_left=35    flanking_right=35   key=NC_001416__13180__1__NC_001416__13214__1__4____35__35__0__0 max_left=17 max_left_minus=17   max_left_plus=0 max_min_left=0  max_min_left_minus=0    max_min_left_plus=0 max_min_right=14    max_min_right_minus=14  max_min_right_plus=0    max_right=14    max_right_minus=14  max_right_plus=0    min_overlap_score=14    pos_hash_score=1    reject=NJ,COV   side_1_annotate_key=gene    side_1_overlap=4    side_1_redundant=0  side_2_annotate_key=gene    side_2_overlap=0    side_2_redundant=0  total_non_overlap_reads=1   total_reads=1
    RA   12      NC_001416   14266   1   .   G   frequency=1 new_cov=44/31   quality=186.3   ref_cov=0/0 tot_cov=44/31
    JC   5       NC_001416   14869   -1  NC_001416   15609   -1  0   alignment_overlap=7 coverage_minus=1    coverage_plus=0 flanking_left=35    flanking_right=35   key=NC_001416__14869__0__NC_001416__15616__0__7____35__35__0__0 max_left=21 max_left_minus=21   max_left_plus=0 max_min_left=0  max_min_left_minus=0    max_min_left_plus=0 max_min_right=7 max_min_right_minus=7   max_min_right_plus=0    max_right=7 max_right_minus=7   max_right_plus=0    min_overlap_score=7 pos_hash_score=1    reject=NJ,COV   side_1_annotate_key=gene    side_1_overlap=7    side_1_redundant=0  side_2_annotate_key=gene    side_2_overlap=0    side_2_redundant=0  total_non_overlap_reads=1   total_reads=1

# Format specification

## Version line

The first line of the file must define that this is a file and the
version of the file specification used:

    #=GENOME_DIFF 1.0

Only version 1.0 is defined.

## Metadata lines

Lines beginning with `#=<name> <value>` are interpreted as metadata.
(Thus, the first line is assigning a metadata item named GENOME_DIFF a
value of 1.0.) Names cannot include whitespace characters. Values may
include whitespace characters. In most cases, the values for lines with
the same name are concatenated with single spaces added between them or
interpreted as a list.

Common but optional metadata fields include:

`TITLE`
The name of the sample. If this field is not provided, the name of the
file (removing the .gd suffix) is used for this field.

`AUTHOR`
Name of person who curated the file.

`PROGRAM`  
Name and version of software program that generated the file.

`CREATED`  
Date on which the file was created.

`TIME`  
Time point the sample is from, in days, generations, or any other unit
of measurement. Ex: 1, 2, 15000

`POPULATION`  
Name/designation for the population the sample is from. Ex: Ara–3 / MA-1

`TREATMENT`  
Experimental treatment group for this population. Ex: LB medium / LTEE

`CLONE`  
Name/designation for a clonal isolate, Ex: A, B, REL10863

`REFSEQ`  
Location of the reference sequence file. Ex:
/here/is/an/absolute/path/to/the/file.gb

`TOPOLOGY`  
Sets the topology of one reference sequence: its sequence ID, then
`CIRCULAR` or `LINEAR`, separated by tabs or spaces. Ex: MK994515 CIRCULAR

`gdtools APPLY` (and `breseq --apply-check`) set that sequence's
topology in the reference they write, before applying any mutations
in the file, so a mutation that crosses the origin of a sequence
declared circular this way is valid. Use it for a plasmid or phage
genome that a database records as linear but whose ends are joined in
the reads. May appear multiple times, once per sequence. A sequence ID
that is not in the reference is an error. FASTA output cannot record
topology; write GenBank or GFF3.

`ADAPTSEQ`  
Location of the adaptor sequence file. Ex:
relative/path/to/the/adaptors.fa

`READSEQ`  
Location of the read sequence file. Ex:
https://place.org/url/for/file/download.fastq

REFSEQ, ADAPTSEQ, and READSEQ entries are interpreted as lists of
multiple files to process/include if they appear multiple times. The
location value for theese fields can be a URL or an absolute/relative
file path.

Some of these metadata fields are used to name and sort samples by
`gdtools COMPARE` and by other utilities.

## Comment lines

Lines beginning with whitespace and # are comments. Comments may not
occur at the end of a data or metadata line. They must be on a line by themselves.

## Data lines

Data lines describe either a mutation or evidence from an analysis that
can potentially support a mutational event. Data fields are
*tab-delimited*. Each line begins with several fields containing
information common to all types, continues with a fixed number of
type-specific fields, and ends with an arbitrary number of `name=value`
pairs that store optional information.

1.  **type** *\<string>*

    type of the entry on this line.

2.  **id or evidence-id** *\<uint32>*

    For evidence and validation lines, the id of this item. For mutation
    lines, the ids of all evidence or validation items that support this
    mutation. May be set to '.' if a line was manually edited.

3.  **parent-ids** *\<uint32>*

    ids of evidence that support this mutation. May be set to '.' or
    left blank.

*mutation* types are 3 letters: SNP, SUB, DEL, INS, MOB, AMP, CON, INV.

*evidence* types are 2 letters: RA, MC, JC, UN, CN, SC, DP, MP, PD, LN.

*validation* types are 4 letters: TSEQ, PFLP, RFLP, PFGE, PHYL, CURA.

## Mutational Event Types

### SNP: Base substitution mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment of base to replace.

6.  **new_seq** *\<char>*

    new base at position.

### SUB: Multiple base substitution mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in the reference sequence of the first base that will be
    replaced.

6.  **size** *\<uint32>*

    number of bases *after* the specified reference position to replace
    with **new_seq**.

7.  **new_seq** *\<string>*

    new bases to substitute.

### DEL: Deletion mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment of first deleted base.

6.  **size** *\<uint32>*

    number of bases deleted in reference.

#### Additional DEL named fields

-   **mediated=***\<mobile_element_family>*  
    This deletion appears to be mediated by a molecular event involving
    a mobile element such as a transposon. A copy of the mobile element
    is found on the boundary of the deleted region and a new junction at
    the opposite end of the deletion matches the end of the mobile
    element.

-   **between=***\<repeat_family>*  
    This deletion appears to result from homologous recombination or
    polymerase slipping between two existing copies of the same genomic
    repeat (e.g. tRNA, IS element) in the genome. One copy of the repeat
    is deleted by this event.

-   **repeat_seq=***\<string>*, **repeat_length=***\<uint32>*, **repeat_ref_num=***\<uint32>*, **repeat_new_copies=***\<uint32>*  
    This deletion is in a short sequence repeat consisting of tandem
    copies of **repeat_seq** repeated **repeat_ref_num** times in the
    ancestor and **repeat_new_copies** after a mutation. To be annotated
    in this way the copy of the repeat in the reference genome must
    consist of at least two repeat copies and have a length of five of
    more total bases (**repeat_length** × **repeat_ref_num** ≥ 5).

### INS: Insertion mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment. New bases are inserted
    *after* this position.

6.  **new_seq** *\<string>*

    new bases to be inserted in the reference.

#### Additional INS named fields

-   **repeat_seq=***\<string>*, **repeat_length=***\<uint32>*, **repeat_ref_num=***\<uint32>*, **repeat_new_copies=***\<uint32>*  
    This insertion is in a short sequence repeat consisting of tandem
    copies of **repeat_seq** repeated **repeat_ref_num** times in the
    ancestor and **repeat_new_copies** after a mutation. To be annotated
    in this way the copy of the repeat in the reference genome must
    consist of at least two repeat copies and have a length of five of
    more total bases (**repeat_length** × **repeat_ref_num** ≥ 5).

-   **insert_position=***\<uint32>*  
    Used when there are multiple insertion events after the same
    reference base to order the insertions. This typically happens in
    polymorphism mode and when manually breaking up an insertion of
    bases into distinct mutational events when this is supported by
    phylogenetic information. Numbering of insert positions begins with
    1.

### MOB: Mobile element insertion mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment of the first duplicated base
    at the target site.

6.  **repeat_name** *\<string>*

    name of the mobile element. Should correspond to an annotated
    **repeat_region** or **mobile_element** feature in the reference
    sequence.

7.  **strand** *\<1/-1>*

    strand of mobile element insertion.

8.  **duplication_size** *\<uint32>*

    number of target site bases duplicated during insertion of the
    mobile element, beginning with the specified reference position. If
    the value of this field is negative, then it indicates that the
    absolute value of this number of bases were deleted at the target
    site beginning with the specified position. If the value of this
    field is zero, then the there were no duplicated bases, and the
    mobile element was inserted after the specified base position.

#### Additional MOB named fields

-   **del_start=***\<uint32>*, **del_end=***\<uint32>*  
    Delete this many bases from the start or end of the inserted mobile
    element. This deletion occurs with respect to the top strand of the
    genome after the element is flipped to the orientation with which it
    will be inserted.

-   **ins_start=***\<string>*, **ins_end=***\<string>*  
    Append the specified bases to the start or end of the inserted
    mobile element. These insertions occur after any deletions and will
    be inside of any duplicated target site bases.

-   **mob_region**=*\<seq_id:start-end \>*  
    Use the existing copy of the mobile element specified as a
    seq_id:start-end region to apply this mutation. Useful when
    different annotated members of a mobile element family have slightly
    different sequences.

### AMP: Amplification mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment.

6.  **size** *\<uint32>*

    number of bases duplicated starting with the specified reference
    position.

7.  **new_copy_number** *\<uint32>*

    new number of copies of specified bases.

#### Additional AMP named fields

-   **between=***\<repeat_family>*  
    This amplification appears to result from homologous recombination
    or polymerase slipping between two existing copies of the same
    genomic repeat (e.g. tRNA, IS element) in the genome. This repeat
    appears on the boundary of each copy of the specified region.

-   **mediated=***\<repeat_family>*, *mediated_strand=*\<1/-1>\*  
    This amplification is mediated by a simultaneous new insertion of a
    mobile element (or other repeat element). New copies of the inserted
    element are added in the specified strand orientation between each
    new copy of the amplified region. Both of these attributes must be
    specified for the mutation.

-   **mob_region**=*\<seq_id:start-end \>*  
    Only valid for 'mediated' amplifications. Use the existing copy of
    the mobile element specified as a seq_id:start-end region to apply
    this mutation. Useful when different annotated members of a mobile
    element family have slightly different sequences.

### CON: Gene conversion mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment that was the target of gene
    conversion from another genomic location.

6.  **size** *\<uint32>*

    number of bases to replace in the reference genome beginning at the
    specified position.

7.  **region** *\<sequence:start-end>*

    Region in the reference genome to use as a replacement (the donor),
    in the coordinates of the original reference. Without a **strand**
    key, the order of the coordinates gives the direction: when *start*
    is greater than *end*, the reverse complement of that region is used.
    A region of one base (*start* equal to *end*) is allowed.

-   **strand**=*\<1/-1>*  
    Strand of the donor. When this key is present the direction comes
    from it alone, and the region always runs from *start* to *end* along
    the sequence: `strand=-1` uses the reverse complement of that range,
    including a range of one base, whose direction the coordinates cannot
    show. A *start* greater than *end* then means that the region crosses
    the origin of a circular sequence (*start* to the end of the
    sequence, followed by 1 to *end*).

**Which genome the donor is read from.** The region names bases of the
original reference, but the donor is read from the genome as it is when
the mutation is applied, with the mutations before it already in place.
`gdtools APPLY` follows those bases to wherever they are now: an earlier
insertion or deletion elsewhere moves the donor, sequence inserted
inside it becomes part of it, bases deleted from it are left out, and a
donor inside an earlier inversion is read from its other strand.

Mutations are applied in order of position, as everywhere else in a
Genome Diff. A mutation located in the donor is therefore in the copy if
its position comes before the position of the CON (or INT) on the same
sequence, or if its sequence comes earlier in the reference, and it is
not in the copy otherwise. Give a mutation `before=<id of the CON or
INT>` to apply it first so that the copy carries it. This is the same
choice **before** makes for a mutation inside an amplified region.

`breseq` and `gdtools NORMALIZE` create CON mutations. When applying a
cluster of SNP, INS, DEL, and SUB mutations makes a region an exact copy
of another region of the reference (on either strand or on another
sequence) over a long enough stretch, they replace those mutations with
one CON that has its maximal extent: the tract is the whole stretch over
which the converted region and the donor are identical, including the
flanking bases that already matched, and the region is the donor bases
that align to it. The CON inherits the evidence of the mutations it
replaced, and applying it gives the same genome as applying them.

`breseq` also reads the alignments, because inside a converted tract the
reads tie between the two copies or match the donor, so no mutation is
called there. It extends each CON, or predicts one from unexplained
missing coverage, over every position where the two copies differ and
the reads carrying the donor's base are twice as many as the donor
alone provides, and attaches the missing coverage, discordant pair, copy
number, and read alignment evidence the conversion produced
(`--no-gene-conversion-prediction` turns this off).

### INT: Integration mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment that was the target of
    integration from another genomic location.

6.  **size** *\<uint32>*

    number of bases to replace in the reference genome beginning at the
    specified position.

7.  **region** *\<sequence:start-end>*

    Region in the reference genome to use as a replacement (the donor).
    It is read exactly as for a CON: see **region**, **strand**, and
    "Which genome the donor is read from" above. A *size* of 0 inserts
    the donor after *position* without replacing anything.

-   **strand**=*\<1/-1>*  
    Strand of the donor, as for a CON. With this key a *start* greater
    than *end* is a region that crosses the origin of a circular
    sequence, which is how a whole plasmid opened at any point is
    written (for example `plasmid:5001-5000` with `strand=1`).

-   **mediated=***\<repeat_family>*, *mediated_strand=*\<1/-1>\*  
    The integration came with a new copy of a mobile element (or other
    repeat element). The copy is added in the specified strand
    orientation between the sequence before the integration site and the
    donor. Both of these attributes must be specified. **mob_region** may
    be given as for an AMP to choose which existing copy is used.

-   **delete**=*1*  
    The donor moved instead of being copied: after it has been put at
    its new location it is removed from where it was. Without this key
    the donor stays, so the genome gains a copy. A mutation located in
    the donor must then say `before=<id of this INT>` (it moves with the
    donor), since there is nothing left there to apply it to afterwards.
    A sequence whose bases are all removed this way, such as a plasmid
    that integrated whole, is dropped from the output. An integration
    that is really two events, such as loss of a prophage followed by
    reinfection at a new site, is better written as a DEL and an INT so
    that it is counted as two mutations.

An integration is one event and should be one INT, so that it is
counted once. For example, a 100-kb circular plasmid that integrated
into the chromosome at position 500000, opened at its base 20001, with a
new forward copy of IS3 at the upstream junction, and that is no longer
present as a free plasmid:

    INT  5  .  chromosome  500000  0  plasmid:20001-20000  strand=1  mediated=IS3  mediated_strand=1  delete=1

### What is the difference between a CON and an INT?

Gene conversions generally don't add or remove genes from a genome. They
just exchange a few bases between homologous genes. Therefore, gene
annotations are not changed by applying a CON mutation to a genome. On
the other hand, integration implies that new genes are being added to a
sequence. Thus, gene annotations are copied over to the inserted bases
when applying an INT mutation to a genome.

### INV: Inversion mutation

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment.

6.  **size** *\<uint32>*

    number of bases in inverted region beginning at the specified
    reference position.

## Standard name=value pairs

### Counting Mutations

These attributes affect how molecular events in a `GenomeDiff` are
counted for summary purposes. They can be properties of any mutation
entry.

-   **adjacent**=*\<repeat_family>*

    > This mutation is adjacent to the specified element. For example,
    > it may be an insertion of a base next to a mobile element. One may
    > want to ignore mutations in this category for certain analyses
    > because they may represent hotspots with atypical mutation rates.

-   **with**=*\<mutation_id>*

    > This mutation should not be counted separately. It should be
    > counted as a **single** molecular event with the other specified
    > mutation (which does not need a with tag)

### Applying Mutations

These advanced attributes control how mutations are applied when using
`gdtools APPLY` to build a new reference genome from the original
reference genome and a `GenomeDiff` and when building phylogenetic trees
from multiple samples. They are not generated automatically by
_breseq_.

-   **before**=*\<mutation_id>*

    Apply this mutation before another mutation. For example, did a
    base substitution occur after a region was duplicated, thus it is
    only in one copy or did it occur before the duplication, thus
    altering both copies? Did a base substitution happen before a
    deletion, hiding a mutation that should be included in any
    phylogenetic inference? When this attributes is present, mutations
    will be applied in order according to their genomic positions.

-   **within**=*\<mutation_id>*or
    **within**=*\<mutation_id>:\<insert_position>* or
    **within**=*\<mutation_id>:\<copy_index>*

    This mutation happens within a different mutation. These options
    can specify, for example, that a base substitution happens in the
    second copy of a duplicated region. If *\<mutation_id>* refers to
    an AMP, then it must be of the form *\<mutation_id>:\<copy_index>*
    and the mutation is placed in the corresponding copy of the
    specified coordinates. If *\<mutation_id>* refers to an INS, then
    it must be of the form *\<mutation_id>:\<insert_position>*, and
    the \<insert_position> of the mutation will be interpreted as
    happening within the INS bases that are inserted, so that it can
    change those new bases. This coordinate is local to the new bases,
    so an \<insert_position> of 1 refers to the first inserted base.
    In this case, the main *\<position>* of the mutation must be the
    same as the *\<position> of the INS that it is within.
    If *\<mutation_id>\* refers to a MOB with no *\<copy_index>*, then
    the mutation is placed within the newly inserted sequence of the
    mobile element with the position of the mutation interpreted as
    happening on the new genome after the MOB bases are inserted. If
    it refers to a MOB and is of the form
    *\<mutation_id>:\<copy_index>*, then the mutation is placed within
    the specified copy of the target site duplication.

-   **deleted**=*1*

    The sequence change caused by this mutation was made irrelevant by
    subsequent mutations that deleted or further changed the affected
    region. Annotation of this mutation in the given genome was
    inferred based on phylogeny. It will not be applied when
    generating the mutated genome.

-   **apply_size_adjust**=*\<int32\>*

    When applying the mutation change its size by this number. Usually used for DEL mutations
    and complicated cases. See the [Common Curation Cases](tutorial-curation-common-cases.md)
    tutorial for an example.

### Original Coordinates

These attributes are added to every mutation and evidence entry by `breseq --apply-check`, which
analyzes reads against a reference that had a set of mutations applied to it first. The positional
fields of the entry are then in the coordinates of that mutated reference, and these give the same
coordinates in the original reference. There is one for each positional field of the entry type:

-   **original_position**=*\<int32\>* (mutations, `RA`, `SC`, `MP`)
-   **original_start**=*\<int32\>*, **original_end**=*\<int32\>* (`MC`, `CN`, `UN`)
-   **original_side_1_position**=*\<int32\>*, **original_side_2_position**=*\<int32\>* (`JC`, `DP`, `PD`)
-   **original_position**, **original_end**, **original_position_2**, **original_end_2** (`LN`)

    The coordinate of the same base in the original reference. A base of an applied inversion
    maps to the base it was read from, so coordinates inside one run backwards.

-   **original_\<field\>_offset**=*\<int32\>*

    Present when the base is inside sequence that an applied mutation inserted (an `INS`, `MOB`,
    the added copies of an `AMP`, or the donor sequence of a `CON`/`INT`), so it has no base of its
    own in the original reference. `original_<field>` is then the last original base before the
    inserted sequence (0 if the insertion is at the very start of the sequence), and this is how
    many bases into the inserted sequence the position lies: an offset of 1 is the first inserted
    base.

## Evidence Types

### RA: Read alignment evidence

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment.

6.  **insert_position** *\<uint32>*

    number of bases inserted after the reference position to get to this
    base. An value of zero refers to the base. A value of 5 means that
    this evidence if for the fifth newly inserted column after the
    reference position.

7.  **ref_base** *\<char>*

    base in the reference genome.

8.  **new_base** *\<char>*

    new base supported by read alignment evidence.

### MC: Missing coverage evidence

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **start** *\<uint32>*

    start position in reference sequence fragment.

6.  **end** *\<uint32>*

    end position in reference sequence of region.

7.  **start_range** *\<uint32>*

    number of bases to offset *after* the **start position** to define
    the upper limit of the range where the start of a deletion could be.

8.  **end_range** *\<uint32>*

    number of bases to offset *before* the **end position** to define
    the lower limit of the range where the start of a deletion could be.

Essentially this is evidence of missing coverage between two positions
in the ranges \[start, start+start_range\] \[end-end_range, end\].

### CN: Copy number evidence

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **start** *\<uint32>*

    start position in reference sequence fragment.

6.  **end** *\<uint32>*

    end position in reference sequence of region.

7.  **copy_number** *\<float>*

    copy number of the region relative to the single-copy level of this
    reference sequence. A whole number in consensus mode. In polymorphism
    mode (`-p`) copy number is called on a continuous grid, so this may be
    fractional — 1.4 means the region was measured at 1.4 times single-copy
    depth, which may be a subpopulation carrying a duplication, a mixed
    sample, or aneuploidy. It does not distinguish between them.

    Unlike an `AMP` mutation's **new_copy_number**, which is a count of
    copies in a genome and is always a positive integer, this field is a
    measurement. An `AMP` predicted from a fractional `CN` carries the
    rounded value.

Named fields:

-   **tile_size** *\<uint32>*

    width in bases of the sliding window the copy number was called over.

-   **relative_coverage** *\<float>*

    average bias-corrected coverage across the region, on the same scale as
    **copy_number**: 1.0 is this reference sequence's own single-copy level.
    It is the measurement, where **copy_number** is the level the model
    settled on, so the two are close but need not be equal. (How a whole
    reference sequence compares to the rest of the analysis is a different
    question, reported per sequence in the summary rather than here.)

Only regions whose copy number differs from 1 are reported.

### JC: New junction evidence

4.  **side_1\_seq_id** *\<string>*

    id of reference sequence fragment containing side 1 of the junction.

5.  **side_1\_position** *\<uint32>*

    position of side 1 at the junction boundary.

6.  **side_1\_strand** *\<1/-1>*

    direction that side 1 continues matching the reference sequence

7.  **side_2\_seq_id** *\<string>*

    id of reference sequence fragment containing side 2 of the junction.

8.  **side_2\_position** *\<uint32>*

    position of side 2 at the junction boundary.

9.  **side_2\_strand** *\<1/-1>*

    direction that side 2 continues matching the reference sequence.

10. **overlap** *\<uint32>*

    Number of bases that the two sides of the new junction have in
    common.

### MP: Missing pair evidence

A point where a *novel* sequence &mdash; one present in neither the reference nor any candidate
junction &mdash; has been inserted. A fragment spanning such a point puts one mate in reference
sequence, where it maps, and the other in the insert, where it maps nowhere. The mapped mates
therefore pile up facing the insertion point. This is precisely the case neither `JC` nor `DP` can
see: `JC` needs a read split across the breakpoint with both halves mapping, `DP` needs both mates
mapped. `MP` is the only evidence type that can see sequence absent from the reference entirely.

`MP` is **one-sided**: it marks where the insert begins, not what it is or how long. A real insertion
normally produces two `MP` items, one per shoulder, on opposite strands.

A read supports an `MP` call only when its mate produced *no alignment at all*. A mate that aligns
over part of its length is a partially-aligning read &mdash; the signal `SC` reports &mdash; not
evidence that its sequence is missing from the reference.

Predicted by default. Pass `--no-missing-pair-prediction` to turn it off. This functionality is
experimental.

Line specification:

1.  **type** *\<string>*

    type of the entry. Always `MP` for missing pair evidence.

2.  **id or evidence-id** *\<uint32>*

    unique identifier for this entry.

3.  **parent-ids** *\<uint32>*

    ids of evidence that support this mutation. May be set to `.` or empty.

4.  **seq_id** *\<string>*

    id of the reference sequence fragment containing the insertion point.

5.  **position** *\<uint32>*

    last retained reference base on the flank the supporting reads sit on.

6.  **strand** *\<1/-1>*

    `-1` when the retained flank is at or below **position** and the insert lies to its right;
    `+1` for the mirror image.

Notable name=value pairs:

*   **score** *\<float>* — minus the log10 of the expected number of positions anywhere in the
    reference where this many of the reads on one strand would lose their mates by chance, given the
    genome-wide rate at which mates fail to align and how unevenly that rate is spread. A score of 0
    means one such position is expected per genome, 3 means one per thousand genomes. **This is the
    test that decides an `MP` call**; every other field below is a local sanity check. The null it is
    measured against is fitted to the run itself and reported in the "Missing pair (MP) evidence
    gates" table of `summary.html`.
*   **unpaired_read_count** — supporting reads: mapped, on the crossing strand, with the flank on the
    kept side, and with a mate that aligned nowhere.
*   **window_read_count** — *every* crossing-strand read on the kept flank within the counting
    window. This is the denominator **score** uses, and the one the genome-wide null is measured
    over.
*   **spanning_pair_count** — pairs whose mate aligns *past* the insertion point, into the sequence
    the insert would occupy. Those molecules demonstrably carry reference sequence there, so they are
    evidence against the call.
*   **total_read_count** — `unpaired_read_count + spanning_pair_count`. This is the denominator
    **frequency** uses, and it is deliberately *not* `window_read_count`: a pair whose mate never
    reached the insertion point cannot speak to the call either way.
*   **frequency**, **frequency_lower**, **frequency_upper** — of the molecules that could have
    contradicted this call, the fraction that instead lost their mate, with 95% confidence bounds.
    This says how much of the sample carries the insertion; it does *not* say whether the insertion
    is there, which is **score**'s job.
*   **distinct_read_count** — distinct outer coordinates among the supporting reads, so that PCR
    duplicates of one molecule cannot carry a prediction.
*   **candidate_unpaired_count** — peak in-window count while the candidate region was open. A seed
    diagnostic; nothing is gated on it.
*   **redundant** — present when a majority of the supporting reads mapped to more than one place.

### PD: Pair distance evidence

A point where the read pairs whose unsequenced middle gap spans it map at a systematically different
distance from the one the sequencing library predicts. Pairs mapping *farther* apart than expected
mean the sample is missing reference sequence there; pairs mapping *closer together* mean sequence
was added. Neither shift has to be large enough to make any individual pair discordant, which is what
distinguishes PD from `JC` (which needs a read split across the breakpoint) and from `DP` (which
tests each pair on its own, and applies no cutoff at all on the short side).

Predicted by default. Pass `--no-pair-distance-prediction` to turn it off. This functionality is
experimental.

Line specification:

4.  **side_1\_seq_id** *\<string>*

    id of reference sequence fragment containing side 1.

5.  **side_1\_position** *\<uint32>*

    last retained base of the left flank.

6.  **side_1\_strand** *\<1/-1>*

    always -1: the retained flank lies at coordinates at or below side_1\_position.

7.  **side_2\_seq_id** *\<string>*

    id of reference sequence fragment containing side 2.

8.  **side_2\_position** *\<uint32>*

    first retained base of the right flank. The two sides therefore bracket exactly the reference
    bases the event removed, and are adjacent when it removed none.

9.  **side_2\_strand** *\<1/-1>*

    always +1.

Notable name=value pairs:

*   **size_shift** *\<int32>* — the estimated shift in mapping distance, in bases. Positive means
    reference sequence is missing from the sample (a deletion of that many bases, which is also the
    separation of the two sides). Negative means sequence was added, and the sides are adjacent: PD
    cannot place inserted sequence in the reference, and it cannot tell a pure insertion of *I* bases
    from a replacement of *k* reference bases by *k + I* inserted ones, so it reports the minimal
    reading and lets `size_shift` carry the length.
*   **size_shift_lower**, **size_shift_upper** — profile-likelihood interval for `size_shift`. A call
    whose interval includes zero is rejected.
*   **position_range** *\<uint32>* — width of the interval of positions the supporting pairs agree
    on. Zero means they pin a single base, which normally happens only when the call snapped onto a
    junction.
*   **shifted_pair_count**, **normal_pair_count**, **ambiguous_pair_count** — of the pairs sampled
    across this point, how many had a distance that decisively supports the call, decisively argues
    against it, and neither. The frequency is computed from the first two.
*   **distinct_pair_count** — distinct fragment ends among the supporting pairs, so that PCR
    duplicates of one molecule cannot carry a prediction.
*   **snapped_to_junction** — present when the coordinates were taken from a validated split-read
    junction inside the interval, and are therefore exact to the base.

### LN: Read linkage evidence

Which `RA` pileup columns carry their variant alleles in the *same reads*. `RA` evidence is called
one column at a time, so on its own it cannot say whether a base substitution and the inserted base
next to it are one event at 30% or two events that happen to have similar frequencies. An LN records
what the reads spanning the columns say, and it is the only thing that lets breseq join polymorphic
`RA` columns into one `INS`, `DEL` or `SUB` with one frequency in polymorphism mode. Two kinds exist:

*   A **contiguous** LN (`contiguous=1`) covers a run of adjacent columns. Each read spanning the run
    contributes its allele string, the run is fit as a mixture of haplotypes, and every haplotype
    that is called (`haplotype_predictions`) becomes a mutation of its own at its fitted frequency.
    So a site where one lineage carries an inserted A and another an inserted AC is reported as
    `INS A` and `INS AC`, each at its own frequency, which is what a time course needs when one
    mutation arose on top of another. `linked=1` says the haplotype carrying every column's variant
    is itself called.
*   A **nearby** LN (`contiguous=0`) compares two runs within a read length of each other and counts
    the reads spanning both by which alleles they pair up, giving a cis/trans reading. It never merges
    anything.

Produced in polymorphism mode, and in consensus mode under `--realign all` (where a haplotype is
called `consensus` only when it is confidently the majority, exactly as an `RA` column is). Pass
`--no-linkage` to turn it off. Columns are named by
coordinate, not by `RA` id, because ids are renumbered when evidence files are merged. LN items carry
no gene annotation. In the HTML output an LN is shown only on the evidence page of the mutation it
licensed, beneath that mutation's `RA` table; unlinked runs and nearby (cis/trans) items are recorded
in the `.gd` file and not displayed.

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment.

5.  **position** *\<uint32>*

    reference position of the first column of the run.

6.  **insert_position** *\<uint32>*

    insert position of the first column, in `RA` column numbering (0 = the reference base itself,
    1 = the first base inserted after it).

7.  **end** *\<uint32>*

    reference position of the last column of the run.

8.  **insert_end** *\<uint32>*

    insert position of the last column.

Notable name=value pairs:

*   **contiguous** *\<0/1>* — 1 for a run of adjacent columns, 0 for the comparison of two nearby
    runs, whose second run is given by **position_2**, **insert_position_2**, **end_2**,
    **insert_end_2**.
*   **haplotype_frequencies**, **haplotype_frequency_lower**, **haplotype_frequency_upper**,
    **haplotype_scores**, **haplotype_predictions** — `<allele string>:<value>` lists over the run's
    haplotypes (the reference string first; scores, bounds and predictions omit it): the fitted
    frequency of each haplotype, its profile-likelihood bounds, the log10 evidence that it is present
    at all, and the verdict `consensus`, `polymorphism` or `none`, decided exactly as an `RA` column
    is (consensus when the score clears the consensus score cutoff and the upper bound the consensus
    frequency cutoff; polymorphism when the score clears the polymorphism score cutoff and the lower
    bound the polymorphism frequency cutoff). Every haplotype not `none` is reported as a mutation
    carrying that frequency (1 when consensus); the mutation lists the LN among its evidence.
*   **linked** *\<0/1>* — 1 when the all-variant haplotype is called.
*   A column named in `--user-evidence-gd` is still reported on its own, at the column's frequency,
    in addition to the haplotype mutations; a haplotype identical to that user mutation is not
    reported twice.
*   **ref_haplotype**, **new_haplotype** — the allele strings over the run's columns for the reference
    and for the all-variant haplotype, one character per column (`.` is a deletion, or no base at an
    inserted column). For a nearby LN, the two runs' strings joined by `/`.
*   **haplotypes** — read counts of the allele strings observed among reads spanning the whole run,
    e.g. `CA:12,.T:80,other:1`. For a nearby LN, counts of reads by (allele in run 1, allele in run
    2) with `R` for reference and `V` for variant, e.g. `RR:80,RV:2,VR:1,VV:12`.
*   **spanning_reads** — how many reads span the whole run (or both runs).
*   **frequency**, **frequency_lower**, **frequency_upper**, **score** — for a contiguous LN, the
    all-variant haplotype's fitted frequency, its profile-likelihood bounds, and the log10 evidence
    that it is present at all.
*   **phase** *\<cis/trans/unresolved>* — for a nearby LN: `cis` when nearly all variant-carrying
    shared reads carry both variants, `trans` when nearly none do and each variant is seen on its own.
    A summary of the counts, not a test.
*   **realigned** *\<0/1>* — 1 when the frequency was refined by re-scoring the spanning reads against
    the candidate haplotype sequences (see `--realign`); **pileup_frequency** then keeps the
    column-based value it replaced. The same two keys appear on an `RA` column that was re-scored
    on its own (a polymorphic indel by default, every column under `--realign all`), whose
    `frequency`, bounds and major/minor base then come from the re-scoring while
    `allele_frequencies` and the coverage counts remain the column's.
*   **reject** — `RA_REJECTED` when a column of the run was itself rejected, which voids the link.

### UN: Unknown base evidence

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **start** *\<uint32>*

    start position in reference sequence of region.

6.  **end** *\<uint32>*

    end position in reference sequence of region.

## Validation Types

These items indicate that mutations have been validated by further,
targeted experiments.

### CURA: True-positive curated by an expert

An expert has examined the data output from a prediction program and
determined that this mutations is a true positive.

Line specification:

4.  **expert** *\<string>*

    Name or initials of the person who predicted the mutation.

### FPOS: False-positive curated by an expert

An expert has examined the raw read data and determined that this
predicted mutation is a false positive.

Line specification:

4.  **expert** *\<string>*

    Name or initials of the person who predicted the mutation.

### PHYL: Phylogenetic comparison

This validation was transferred from validation in another, related
genome.

Line specification:

4.  **gd** *\<string>*

    Name of the genome_diff file containing the evidence.

### TSEQ: Targeted re-sequencing

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **primer1_start** *\<uint32>*

    position in reference sequence of the 5' end of primer 1.

6.  **primer1_end** *\<uint32>*

    position in reference sequence of the 3' end of primer 1.

7.  **primer2_start** *\<uint32>*

    position in reference sequence of the 5' end of primer 2.

8.  **primer2_end** *\<uint32>*

    position in reference sequence of the 3' end of primer 2.

For primer 1, start \< end. For primer 2, end \< start.

### PFLP: PCR-fragment length polymorphism

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **primer1_start** *\<uint32>*

    position in reference sequence of the 5' end of primer 1.

6.  **primer1_end** *\<uint32>*

    position in reference sequence of the 3' end of primer 1.

7.  **primer2_start** *\<uint32>*

    position in reference sequence of the 5' end of primer 2.

8.  **primer2_end** *\<uint32>*

    position in reference sequence of the 3' end of primer 2.

For primer 1, start \< end. For primer 2, end \< start.

### RFLP: Restriction fragment length polymorphism

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **primer1_start** *\<uint32>*

    position in reference sequence of the 5' end of primer 1.

6.  **primer1_end** *\<uint32>*

    position in reference sequence of the 3' end of primer 1.

7.  **primer2_start** *\<uint32>*

    position in reference sequence of the 5' end of primer 2.

8.  **primer2_end** *\<uint32>*

    position in reference sequence of the 3' end of primer 2.

9.  **enzyme** *\<string>*

    Restriction enzyme used to distinguish reference from mutated
    allele.

For primer 1, start \< end. For primer 2, end \< start.

### PFGE: Pulsed-field gel electrophoresis

Changes in fragment sizes of genomic DNA digested with restriction
enzymes and separated by pulsed-field

Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **restriction enzyme** *\<string>*

> Restriction enzyme used to digest genomic DNA and observe fragments.

### NOTE: Note

Generic container for a note about a mutation prediction

Line specification:

4.  **note** *\<string>*

    Free text note.

### MASK: Repeat mask a section

Artificially mask a section of DNA as "N"s. This is useful for creating
modified reference sequences, particularly for targeted sequencing
approaches. Line specification:

4.  **seq_id** *\<string>*

    id of reference sequence fragment containing mutation, evidence, or
    validation.

5.  **position** *\<uint32>*

    position in reference sequence fragment.

6.  **size** *\<uint32>*

    number of bases masked to "N" in reference, including reference
    position.
