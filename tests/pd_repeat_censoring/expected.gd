#=GENOME_DIFF	1.0
#=CREATED	14:50:07 01 Dec 2026
#=PROGRAM	breseq 0.50.0 revision e41be58d94b5
#=COMMAND	./src/breseq/breseq -j 2 -o ./tests/pd_repeat_censoring -r ./tests/pd_repeat_censoring/../data/pd_repeat_censoring/pd_repeat_censoring.fna ./tests/pd_repeat_censoring/../data/pd_repeat_censoring/pd_repeat_censoring_R1.fastq.gz ./tests/pd_repeat_censoring/../data/pd_repeat_censoring/pd_repeat_censoring_R2.fastq.gz
#=REFSEQ	./tests/pd_repeat_censoring/../data/pd_repeat_censoring/pd_repeat_censoring.fna
#=READSEQ	./tests/pd_repeat_censoring/../data/pd_repeat_censoring/pd_repeat_censoring_R1.fastq.gz
#=READSEQ	./tests/pd_repeat_censoring/../data/pd_repeat_censoring/pd_repeat_censoring_R2.fastq.gz
#=CONVERTED-BASES	1185000
#=CONVERTED-READS	7900
#=INPUT-BASES	1185000
#=INPUT-READS	7900
#=MAPPED-BASES	1176000
#=MAPPED-READS	7840
DEL	1	3,4,5,13	pd-repeat-censoring	14401	250	gene_name=–/–	gene_position=intergenic (–/–)	gene_product=–/–	gene_strand=–/–	locus_tag=–/–	mutation_category=large_deletion	position_end=14650	position_start=14401	ref_seq=250-bp
MC	2	.	pd-repeat-censoring	1	218	0	0	gene_name=–/–	gene_position=intergenic (–/–)	gene_product=–/–	gene_strand=–/–	ignore=SEQUENCE_END	left_inside_cov=0	left_outside_cov=NA	locus_tag=–/–	right_inside_cov=36	right_outside_cov=37	sequence_end_zero_coverage_length=2
MC	3	.	pd-repeat-censoring	14401	14650	0	0	gene_name=–/–	gene_position=intergenic (–/–)	gene_product=–/–	gene_strand=–/–	left_inside_cov=0	left_outside_cov=60	locus_tag=–/–	right_inside_cov=0	right_outside_cov=60
JC	4	.	pd-repeat-censoring	14400	-1	pd-repeat-censoring	14651	1	0	alignment_overlap=0	coverage_minus=24	coverage_plus=36	flanking_left=150	flanking_right=150	frequency=1.000e+00	frequency_lower=9.479e-01	frequency_upper=1.000e+00	junction_effective_depth=56.00	junction_mixture_iterations=1	junction_possible_overlap_registers=139	junction_possible_overlap_registers_before_trimming=149	key=pd-repeat-censoring__14400__-1__pd-repeat-censoring__14651__1__0____150__150__0__0	max_left=148	max_left_minus=148	max_left_plus=148	max_min_left=69	max_min_left_minus=69	max_min_left_plus=63	max_min_right=74	max_min_right_minus=70	max_min_right_plus=74	max_pos_hash_score=298	max_right=148	max_right_minus=137	max_right_plus=148	neg_log10_pos_hash_p_value=0.3	new_junction_coverage=1.02	new_junction_read_count=56	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=56.00	pos_hash_score=51	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=–/–	side_1_gene_position=intergenic (–/–)	side_1_gene_product=–/–	side_1_gene_strand=–/–	side_1_locus_tag=–/–	side_1_overlap=0	side_1_possible_overlap_registers=143	side_1_possible_overlap_registers_before_trimming=149	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=–/–	side_2_gene_position=intergenic (–/–)	side_2_gene_product=–/–	side_2_gene_strand=–/–	side_2_locus_tag=–/–	side_2_overlap=0	side_2_possible_overlap_registers=144	side_2_possible_overlap_registers_before_trimming=149	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=60
CN	5	.	pd-repeat-censoring	14401	14600	0	gene_name=–/–	gene_position=intergenic (–/–)	gene_product=–/–	gene_strand=–/–	locus_tag=–/–	relative_coverage=0	tile_size=100
CN	6	.	pd-repeat-censoring	19901	20000	0	gene_name=–/–	gene_position=intergenic (–/–)	gene_product=–/–	gene_strand=–/–	ignore=SEQUENCE_END	locus_tag=–/–	relative_coverage=0	sequence_end=end	tile_size=100
UN	7	.	pd-repeat-censoring	1	24
UN	8	.	pd-repeat-censoring	5477	5729
UN	9	.	pd-repeat-censoring	13470	13721
UN	10	.	pd-repeat-censoring	14401	14650
UN	11	.	pd-repeat-censoring	19977	19977
UN	12	.	pd-repeat-censoring	19983	20000
PD	13	.	pd-repeat-censoring	14390	-1	pd-repeat-censoring	14649	1	ambiguous_pair_count=0	candidate_covering_count=37	censoring_corrected_z_score=10.35	distinct_pair_count=36	frequency=1.0000	frequency_lower=0.9202	frequency_upper=1.0000	normal_pair_count=0	position_range=9	score=22.4	seed_z_score=10.15	shifted_pair_count=36	side_1_annotate_key=gene	side_1_gene_name=–/–	side_1_gene_position=intergenic (–/–)	side_1_gene_product=–/–	side_1_gene_strand=–/–	side_1_locus_tag=–/–	side_2_annotate_key=gene	side_2_gene_name=–/–	side_2_gene_position=intergenic (–/–)	side_2_gene_product=–/–	side_2_gene_strand=–/–	side_2_locus_tag=–/–	size_shift=258	size_shift_lower=238	size_shift_upper=278	total_pair_count=36
PD	14	.	pd-repeat-censoring	14884	-1	pd-repeat-censoring	14885	1	ambiguous_pair_count=13	candidate_covering_count=36	distinct_pair_count=4	frequency=0.3077	frequency_lower=0.1127	frequency_upper=0.5726	normal_pair_count=9	position_range=29	reject=PAIR_DISTANCE_SCORE	score=1.4	seed_z_score=-3.50	shifted_pair_count=4	side_1_annotate_key=gene	side_1_gene_name=–/–	side_1_gene_position=intergenic (–/–)	side_1_gene_product=–/–	side_1_gene_strand=–/–	side_1_locus_tag=–/–	side_2_annotate_key=gene	side_2_gene_name=–/–	side_2_gene_position=intergenic (–/–)	side_2_gene_product=–/–	side_2_gene_strand=–/–	side_2_locus_tag=–/–	size_shift=-66	size_shift_lower=-99	size_shift_upper=-32	total_pair_count=26
