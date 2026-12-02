#=GENOME_DIFF	1.0
#=CREATED	17:28:54 01 Dec 2026
#=PROGRAM	breseq 0.50.0 revision 36afc0857578
#=COMMAND	./src/breseq/breseq -j 7 -o tests/long_ltee_ara_m3_32k_mp2800 -r tests/long_ltee_ara_m3_32k_mp2800/../data/downloads/ltee_REL606/REL606.gbk -l 80 --junction-alignment-pair-limit 2000000 tests/long_ltee_ara_m3_32k_mp2800/../data/downloads/ena_SRR098033/SRR098033_1.fastq.gz tests/long_ltee_ara_m3_32k_mp2800/../data/downloads/ena_SRR098033/SRR098033_2.fastq.gz
#=REFSEQ	tests/long_ltee_ara_m3_32k_mp2800/../data/downloads/ltee_REL606/REL606.gbk
#=READSEQ	tests/long_ltee_ara_m3_32k_mp2800/../data/downloads/ena_SRR098033/SRR098033_1.fastq.gz
#=READSEQ	tests/long_ltee_ara_m3_32k_mp2800/../data/downloads/ena_SRR098033/SRR098033_2.fastq.gz
#=CONVERTED-BASES	374458140
#=CONVERTED-READS	10698804
#=INPUT-BASES	1778009800
#=INPUT-READS	50800280
#=MAPPED-BASES	338539811
#=MAPPED-READS	9681279
SNP	1	49	REL606	9972	G	aa_new_seq=T	aa_position=174	aa_ref_seq=N	codon_new_seq=ACC	codon_number=174	codon_position=2	codon_ref_seq=AAC	gene_name=yaaH	gene_position=521	gene_product=conserved inner membrane protein associated with acetate transport	gene_strand=<	genes_overlapping=yaaH	locus_tag=ECB_00010	locus_tags_overlapping=ECB_00010	mutation_category=snp_nonsynonymous	position_end=9972	position_start=9972	ref_seq=T	snp_type=nonsynonymous	transl_table=11
MOB	2	151,152	REL606	16990	IS150	1	3	gene_name=mokC/nhaA	gene_position=intergenic (-32/-496)	gene_product=regulatory protein for HokC, overlaps CDS of hokC/pH-dependent sodium/proton antiporter	gene_strand=</>	genes_promoter=mokC	locus_tag=ECB_00017/ECB_00018	locus_tags_promoter=ECB_00017	mutation_category=mobile_element_insertion	position_end=16992	position_start=16990	ref_seq=ACT	repeat_size=1443
SNP	3	50	REL606	81158	C	aa_new_seq=A	aa_position=245	aa_ref_seq=E	codon_new_seq=GCG	codon_number=245	codon_position=2	codon_ref_seq=GAG	gene_name=setA	gene_position=734	gene_product=broad specificity sugar efflux system	gene_strand=>	genes_overlapping=setA	locus_tag=ECB_00072	locus_tags_overlapping=ECB_00072	mutation_category=snp_nonsynonymous	position_end=81158	position_start=81158	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	4	51	REL606	216480	T	gene_name=tilS/rof	gene_position=intergenic (+9/+40)	gene_product=tRNA(Ile)-lysidine synthetase/modulator of Rho-dependent transcription termination	gene_strand=>/<	locus_tag=ECB_00186/ECB_00187	mutation_category=snp_intergenic	position_end=216480	position_start=216480	ref_seq=C	snp_type=intergenic
SNP	5	52	REL606	247796	C	aa_new_seq=G	aa_position=27	aa_ref_seq=S	codon_new_seq=GGT	codon_number=27	codon_position=1	codon_ref_seq=AGT	gene_name=fadE	gene_position=79	gene_product=acyl-CoA dehydrogenase	gene_strand=<	genes_overlapping=fadE	locus_tag=ECB_00216	locus_tags_overlapping=ECB_00216	mutation_category=snp_nonsynonymous	position_end=247796	position_start=247796	ref_seq=T	snp_type=nonsynonymous	transl_table=11
SNP	6	53	REL606	281923	T	gene_name=ykgK/ykgL	gene_position=intergenic (-406/-369)	gene_product=predicted regulator/hypothetical protein	gene_strand=</>	locus_tag=ECB_00253/ECB_00254	mutation_category=snp_intergenic	position_end=281923	position_start=281923	ref_seq=G	snp_type=intergenic
SNP	7	54	REL606	398061	C	aa_new_seq=A	aa_position=45	aa_ref_seq=G	codon_new_seq=GCC	codon_number=45	codon_position=2	codon_ref_seq=GGC	gene_name=secF	gene_position=134	gene_product=protein export protein SecF	gene_strand=>	genes_overlapping=secF	locus_tag=ECB_00357	locus_tags_overlapping=ECB_00357	mutation_category=snp_nonsynonymous	position_end=398061	position_start=398061	ref_seq=G	snp_type=nonsynonymous	transl_table=11
INS	8	55	REL606	433366	T	gene_name=lon/hupB	gene_position=intergenic (+69/-140)	gene_product=DNA-binding ATP-dependent protease La/HU, DNA-binding transcriptional regulator, beta subunit	gene_strand=>/>	genes_promoter=hupB	locus_tag=ECB_00391/ECB_00392	locus_tags_promoter=ECB_00392	mutation_category=small_indel	position_end=433366	position_start=433366	ref_seq=T	repeat_length=1	repeat_new_copies=8	repeat_ref_copies=7	repeat_seq=T
INS	9	56,57	REL606	473904	GC	gene_name=ybaL	gene_position=coding (1402/1677 nt)	gene_product=predicted transporter with NAD(P)-binding Rossmann-fold domain	gene_strand=<	genes_overlapping=ybaL	locus_tag=ECB_00429	locus_tags_overlapping=ECB_00429	mutation_category=small_indel	position_end=473904	position_start=473904	ref_seq=C
SNP	10	58	REL606	648692	T	aa_new_seq=H	aa_position=69	aa_ref_seq=R	codon_new_seq=CAC	codon_number=69	codon_position=2	codon_ref_seq=CGC	gene_name=mrdB	gene_position=206	gene_product=cell wall shape-determining protein	gene_strand=<	genes_overlapping=mrdB	locus_tag=ECB_00603	locus_tags_overlapping=ECB_00603	mutation_category=snp_nonsynonymous	position_end=648692	position_start=648692	ref_seq=C	snp_type=nonsynonymous	transl_table=11
SNP	11	59	REL606	734488	T	aa_new_seq=T	aa_position=258	aa_ref_seq=A	codon_new_seq=ACT	codon_number=258	codon_position=1	codon_ref_seq=GCT	gene_name=gltA	gene_position=772	gene_product=citrate synthase	gene_strand=<	genes_overlapping=gltA	locus_tag=ECB_00680	locus_tags_overlapping=ECB_00680	mutation_category=snp_nonsynonymous	position_end=734488	position_start=734488	ref_seq=C	snp_type=nonsynonymous	transl_table=11
SNP	12	60	REL606	943475	T	aa_new_seq=I	aa_position=9	aa_ref_seq=M	codon_new_seq=ATA	codon_number=9	codon_position=3	codon_ref_seq=ATG	gene_name=infA	gene_position=27	gene_product=translation initiation factor IF-1	gene_strand=<	genes_overlapping=infA	locus_tag=ECB_00888	locus_tags_overlapping=ECB_00888	mutation_category=snp_nonsynonymous	position_end=943475	position_start=943475	ref_seq=C	snp_type=nonsynonymous	transl_table=11
SNP	13	61	REL606	1331794	A	aa_new_seq=K	aa_position=792	aa_ref_seq=T	codon_new_seq=AAG	codon_number=792	codon_position=2	codon_ref_seq=ACG	gene_name=topA	gene_position=2375	gene_product=DNA topoisomerase I	gene_strand=>	genes_overlapping=topA	locus_tag=ECB_01250	locus_tags_overlapping=ECB_01250	mutation_category=snp_nonsynonymous	position_end=1331794	position_start=1331794	ref_seq=C	snp_type=nonsynonymous	transl_table=11
MOB	14	157,161,2105	REL606	1451972	IS150	-1	3	gene_name=acpD	gene_position=coding (218-220/606 nt)	gene_product=acyl carrier protein phosphodiesterase	gene_strand=<	genes_inactivated=acpD	locus_tag=ECB_01367	locus_tags_inactivated=ECB_01367	mutation_category=mobile_element_insertion	position_end=1451974	position_start=1451972	ref_seq=GAG	repeat_size=1443
MOB	15	162,2106	REL606	1462253	IS150	-1	0	gene_name=mokB/trg	gene_position=intergenic (-15/-326)	gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	gene_strand=</>	genes_promoter=mokB	indeterminate_duplication_size=1	locus_tag=ECB_01377/ECB_01378	locus_tags_promoter=ECB_01377	mutation_category=mobile_element_insertion	position_end=1462253	position_start=1462253	ref_seq=T	repeat_size=1443
DEL	16	103,158	REL606	1462254	66	gene_name=mokB/trg	gene_position=intergenic (-16/-260)	gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	gene_strand=</>	genes_promoter=mokB	locus_tag=ECB_01377/ECB_01378	locus_tags_promoter=ECB_01377	mediated=IS150	mutation_category=large_deletion	position_end=1462319	position_start=1462254	ref_seq=66-bp
DEL	17	62	REL606	1607917	1	gene_name=ECB_01510	gene_position=coding (16/1320 nt)	gene_product=putative tail component of prophage	gene_strand=<	genes_inactivated=ECB_01510	locus_tag=ECB_01510	locus_tags_inactivated=ECB_01510	mutation_category=small_indel	position_end=1607917	position_start=1607917	ref_seq=T
MOB	18	159,172,2115	REL606	1729051	IS150	-1	4	gene_name=ydhV	gene_position=coding (2044-2047/2103 nt)	gene_product=predicted oxidoreductase	gene_strand=<	genes_overlapping=ydhV	locus_tag=ECB_01642	locus_tags_overlapping=ECB_01642	mutation_category=mobile_element_insertion	position_end=1729054	position_start=1729051	ref_seq=GACG	repeat_size=1443
SNP	19	63	REL606	1733343	A	aa_new_seq=N	aa_position=127	aa_ref_seq=D	codon_new_seq=AAT	codon_number=127	codon_position=1	codon_ref_seq=GAT	gene_name=pykF	gene_position=379	gene_product=pyruvate kinase	gene_strand=>	genes_overlapping=pykF	locus_tag=ECB_01645	locus_tags_overlapping=ECB_01645	mutation_category=snp_nonsynonymous	position_end=1733343	position_start=1733343	ref_seq=G	snp_type=nonsynonymous	transl_table=11
DEL	20	108,190	REL606	2032711	23293	between=manB,cpsG	gene_name=[manB]–[cpsG]	gene_product=[manB],manC,insB-14,insA-14,wbbD,wbbC,wzy,wbbB,wbbA,vioB,vioA,wzx,rmlC,rfbA,rfbD,rfbB,galF,wcaM,wcaL,wcaK,wzxC,wcaJ,[cpsG]	genes_inactivated=manB,manC,insB-14,insA-14,wbbD,wbbC,wzy,wbbB,wbbA,vioB,vioA,wzx,rmlC,rfbA,rfbD,rfbB,galF,wcaM,wcaL,wcaK,wzxC,wcaJ,cpsG	locus_tag=[ECB_01932]–[ECB_01954]	locus_tags_inactivated=ECB_01932,ECB_01933,ECB_01934,ECB_01935,ECB_01936,ECB_01937,ECB_01938,ECB_01939,ECB_01940,ECB_01941,ECB_01942,ECB_01943,ECB_01944,ECB_01945,ECB_01946,ECB_01947,ECB_01948,ECB_01949,ECB_01950,ECB_01951,ECB_01952,ECB_01953,ECB_01954	mutation_category=large_deletion	position_end=2056003	position_start=2032711	ref_seq=23293-bp
MOB	21	175,176,2130	REL606	2170662	IS150	-1	3	gene_name=yehZ	gene_position=coding (15-17/918 nt)	gene_product=predicted transporter subunit: periplasmic-binding component of ABC superfamily	gene_strand=<	genes_inactivated=yehZ	locus_tag=ECB_02061	locus_tags_inactivated=ECB_02061	mutation_category=mobile_element_insertion	position_end=2170664	position_start=2170662	ref_seq=AGC	repeat_size=1443
INS	22	64	REL606	2333539	T	gene_name=ECB_02200/nuoN	gene_position=intergenic (+35/+33)	gene_product=YadA protein/NADH dehydrogenase subunit N	gene_strand=>/<	locus_tag=ECB_02200/ECB_02201	mutation_category=small_indel	position_end=2333539	position_start=2333539	ref_seq=T
SNP	23	65	REL606	2389878	T	aa_new_seq=R	aa_position=33	aa_ref_seq=S	codon_new_seq=AGA	codon_number=33	codon_position=3	codon_ref_seq=AGC	gene_name=mepA	gene_position=99	gene_product=penicillin-insensitive murein endopeptidase	gene_strand=<	genes_overlapping=mepA	locus_tag=ECB_02253	locus_tags_overlapping=ECB_02253	mutation_category=snp_nonsynonymous	position_end=2389878	position_start=2389878	ref_seq=G	snp_type=nonsynonymous	transl_table=11
SNP	24	66	REL606	2446984	C	gene_name=mntH/nupC	gene_position=intergenic (-53/-283)	gene_product=manganese transport protein MntH/nucleoside (except guanosine) transporter	gene_strand=</>	genes_promoter=mntH	locus_tag=ECB_02301/ECB_02302	locus_tags_promoter=ECB_02301	mutation_category=snp_intergenic	position_end=2446984	position_start=2446984	ref_seq=A	snp_type=intergenic
SNP	25	67	REL606	2665639	T	aa_new_seq=Q	aa_position=100	aa_ref_seq=L	codon_new_seq=CAG	codon_number=100	codon_position=2	codon_ref_seq=CTG	gene_name=rplS	gene_position=299	gene_product=50S ribosomal protein L19	gene_strand=<	genes_overlapping=rplS	locus_tag=ECB_02495	locus_tags_overlapping=ECB_02495	mutation_category=snp_nonsynonymous	position_end=2665639	position_start=2665639	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	26	68	REL606	2843036	A	aa_new_seq=G	aa_position=198	aa_ref_seq=G	codon_new_seq=GGT	codon_number=198	codon_position=3	codon_ref_seq=GGC	gene_name=amiC	gene_position=594	gene_product=N-acetylmuramoyl-L-alanine amidase	gene_strand=<	genes_overlapping=amiC	locus_tag=ECB_02665	locus_tags_overlapping=ECB_02665	mutation_category=snp_synonymous	position_end=2843036	position_start=2843036	ref_seq=G	snp_type=synonymous	transl_table=11
SNP	27	69	REL606	2999330	A	gene_name=yeeP/flu	gene_position=intergenic (+138/-234)	gene_product=b1999; predicted GTP-binding protein/antigen 43 (Ag43) phase-variable biofilm formation autotransporter	gene_strand=>/>	locus_tag=ECB_02799/ECB_02800	mutation_category=snp_intergenic	position_end=2999330	position_start=2999330	ref_seq=G	snp_type=intergenic
DEL	28	121,182	REL606	3260572	6	gene_name=hflB	gene_position=coding (1593-1598/1935 nt)	gene_product=protease, ATP-dependent zinc-metallo	gene_strand=<	genes_overlapping=hflB	locus_tag=ECB_03043	locus_tags_overlapping=ECB_03043	mutation_category=small_indel	position_end=3260577	position_start=3260572	ref_seq=TTCGCT	repeat_length=6	repeat_new_copies=1	repeat_ref_copies=2	repeat_seq=TTCGCT
SNP	29	70	REL606	3288025	A	aa_new_seq=L	aa_position=79	aa_ref_seq=Q	codon_new_seq=CTA	codon_number=79	codon_position=2	codon_ref_seq=CAA	gene_name=arcB	gene_position=236	gene_product=hybrid sensory histidine kinase in two-component regulatory system with ArcA	gene_strand=<	genes_overlapping=arcB	locus_tag=ECB_03075	locus_tags_overlapping=ECB_03075	mutation_category=snp_nonsynonymous	position_end=3288025	position_start=3288025	ref_seq=T	snp_type=nonsynonymous	transl_table=11
SNP	30	71	REL606	3339313	C	aa_new_seq=S	aa_position=51	aa_ref_seq=Y	codon_new_seq=TCT	codon_number=51	codon_position=2	codon_ref_seq=TAT	gene_name=fis	gene_position=152	gene_product=DNA-binding protein Fis	gene_strand=>	genes_overlapping=fis	locus_tag=ECB_03119	locus_tags_overlapping=ECB_03119	mutation_category=snp_nonsynonymous	position_end=3339313	position_start=3339313	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	31	72	REL606	3401754	A	aa_new_seq=L	aa_position=78	aa_ref_seq=R	codon_new_seq=CTC	codon_number=78	codon_position=2	codon_ref_seq=CGC	gene_name=rpsG	gene_position=233	gene_product=30S ribosomal protein S7	gene_strand=<	genes_overlapping=rpsG	locus_tag=ECB_03192	locus_tags_overlapping=ECB_03192	mutation_category=snp_nonsynonymous	position_end=3401754	position_start=3401754	ref_seq=C	snp_type=nonsynonymous	transl_table=11
SNP	32	73	REL606	3463900	T	aa_new_seq=H	aa_position=218	aa_ref_seq=R	codon_new_seq=CAC	codon_number=218	codon_position=2	codon_ref_seq=CGC	gene_name=envZ	gene_position=653	gene_product=osmolarity sensor protein	gene_strand=<	genes_overlapping=envZ	locus_tag=ECB_03256	locus_tags_overlapping=ECB_03256	mutation_category=snp_nonsynonymous	position_end=3463900	position_start=3463900	ref_seq=C	snp_type=nonsynonymous	transl_table=11
SNP	33	74	REL606	3481820	G	aa_new_seq=A	aa_position=46	aa_ref_seq=T	codon_new_seq=GCC	codon_number=46	codon_position=1	codon_ref_seq=ACC	gene_name=malT	gene_position=136	gene_product=transcriptional regulator MalT	gene_strand=>	genes_overlapping=malT	locus_tag=ECB_03270	locus_tags_overlapping=ECB_03270	mutation_category=snp_nonsynonymous	position_end=3481820	position_start=3481820	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	34	75	REL606	3488669	C	aa_new_seq=A	aa_position=180	aa_ref_seq=S	codon_new_seq=GCG	codon_number=180	codon_position=1	codon_ref_seq=TCG	gene_name=glpR	gene_position=538	gene_product=DNA-binding transcriptional repressor	gene_strand=<	genes_overlapping=glpR	locus_tag=ECB_03274	locus_tags_overlapping=ECB_03274	mutation_category=snp_nonsynonymous	position_end=3488669	position_start=3488669	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	35	76	REL606	3613023	C	gene_name=dctA/yhjK	gene_position=intergenic (-84/+99)	gene_product=C4-dicarboxylate transport protein/predicted diguanylate cyclase	gene_strand=</<	genes_promoter=dctA	locus_tag=ECB_03376/ECB_03377	locus_tags_promoter=ECB_03376	mutation_category=snp_intergenic	position_end=3613023	position_start=3613023	ref_seq=A	snp_type=intergenic
DEL	36	77,78	REL606	3893549	2	gene_name=kup/insJ-5	gene_position=intergenic (+4/-51)	gene_product=potassium transporter/IS150 hypothetical protein	gene_strand=>/>	genes_promoter=insJ-5	locus_tag=ECB_03631/ECB_03632	locus_tags_promoter=ECB_03632	mutation_category=small_indel	position_end=3893550	position_start=3893549	ref_seq=CA
SNP	37	79	REL606	3909807	T	gene_name=hdfR/yifE	gene_position=intergenic (-40/-79)	gene_product=transcriptional regulator HdfR/hypothetical protein	gene_strand=</>	genes_promoter=hdfR,yifE	locus_tag=ECB_03642/ECB_03643	locus_tags_promoter=ECB_03642,ECB_03643	mutation_category=snp_intergenic	position_end=3909807	position_start=3909807	ref_seq=G	snp_type=intergenic
DEL	38	80	REL606	3911972	1	gene_name=yifB/ilvL	gene_position=intergenic (-173/-150)	gene_product=predicted bifunctional enzyme and transcriptional regulator/ilvG operon leader peptide	gene_strand=</>	genes_promoter=ilvL	locus_tag=ECB_03644/ECB_03645	locus_tags_promoter=ECB_03645	mutation_category=small_indel	position_end=3911972	position_start=3911972	ref_seq=T	repeat_length=1	repeat_new_copies=6	repeat_ref_copies=7	repeat_seq=T
SNP	39	81	REL606	4100183	G	aa_new_seq=P	aa_position=350	aa_ref_seq=S	codon_new_seq=CCT	codon_number=350	codon_position=1	codon_ref_seq=TCT	gene_name=hslU	gene_position=1048	gene_product=ATP-dependent protease ATP-binding subunit	gene_strand=<	genes_overlapping=hslU	locus_tag=ECB_03816	locus_tags_overlapping=ECB_03816	mutation_category=snp_nonsynonymous	position_end=4100183	position_start=4100183	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	40	82	REL606	4107018	A	aa_new_seq=P	aa_position=123	aa_ref_seq=P	codon_new_seq=CCT	codon_number=123	codon_position=3	codon_ref_seq=CCA	gene_name=ECB_03822	gene_position=369	gene_product=putative outer membrane lipoprotein	gene_strand=<	genes_overlapping=ECB_03822	locus_tag=ECB_03822	locus_tags_overlapping=ECB_03822	mutation_category=snp_synonymous	position_end=4107018	position_start=4107018	ref_seq=T	snp_type=synonymous	transl_table=11
SNP	41	83	REL606	4180200	G	aa_new_seq=G	aa_position=8	aa_ref_seq=V	codon_new_seq=GGG	codon_number=8	codon_position=2	codon_ref_seq=GTG	gene_name=yjaH	gene_position=23	gene_product=hypothetical protein	gene_strand=>	genes_overlapping=yjaH	locus_tag=ECB_03878	locus_tags_overlapping=ECB_03878	mutation_category=snp_nonsynonymous	position_end=4180200	position_start=4180200	ref_seq=T	snp_type=nonsynonymous	transl_table=11
SNP	42	84	REL606	4201958	C	aa_new_seq=R	aa_position=201	aa_ref_seq=L	codon_new_seq=CGC	codon_number=201	codon_position=2	codon_ref_seq=CTC	gene_name=iclR	gene_position=602	gene_product=DNA-binding transcriptional repressor	gene_strand=<	genes_overlapping=iclR	locus_tag=ECB_03890	locus_tags_overlapping=ECB_03890	mutation_category=snp_nonsynonymous	position_end=4201958	position_start=4201958	ref_seq=A	snp_type=nonsynonymous	transl_table=11
SNP	43	85	REL606	4363338	A	aa_new_seq=G	aa_position=263	aa_ref_seq=G	codon_new_seq=GGA	codon_number=263	codon_position=3	codon_ref_seq=GGC	gene_name=yjeM	gene_position=789	gene_product=predicted transporter	gene_strand=>	genes_overlapping=yjeM	locus_tag=ECB_04028	locus_tags_overlapping=ECB_04028	mutation_category=snp_synonymous	position_end=4363338	position_start=4363338	ref_seq=C	snp_type=synonymous	transl_table=11
DEL	44	86,87	REL606	4431394	2	gene_name=ytfN	gene_position=coding (3526-3527/3780 nt)	gene_product=hypothetical protein	gene_strand=>	genes_overlapping=ytfN	locus_tag=ECB_04092	locus_tags_overlapping=ECB_04092	mutation_category=small_indel	position_end=4431395	position_start=4431394	ref_seq=GG
SNP	45	88	REL606	4433347	G	aa_new_seq=E	aa_position=46	aa_ref_seq=K	codon_new_seq=GAA	codon_number=46	codon_position=1	codon_ref_seq=AAA	gene_name=ytfQ	gene_position=136	gene_product=predicted sugar transporter subunit: periplasmic-binding component of ABC superfamily	gene_strand=>	genes_overlapping=ytfQ	locus_tag=ECB_04096	locus_tags_overlapping=ECB_04096	mutation_category=snp_nonsynonymous	position_end=4433347	position_start=4433347	ref_seq=A	snp_type=nonsynonymous	transl_table=11
DEL	46	148,168,195	REL606	4522339	38944	gene_name=[fimB]–[hsdR]	gene_product=[fimB],fimE,fimA,fimI,fimC,fimD,fimF,fimG,fimH,gntP,uxuA,uxuB,uxuR,yjiC,yjiD,yjiE,iadA,yjiG,yjiH,kptA,yjiJ,yjiK,yjiL,yjiM,yjiN,yjiO,yjiPQ,insA-28,insB-28,yjiV,mcrC,mcrB,yjiW,hsdS,hsdM,[hsdR]	genes_inactivated=fimB,fimE,fimA,fimI,fimC,fimD,fimF,fimG,fimH,gntP,uxuA,uxuB,uxuR,yjiC,yjiD,yjiE,iadA,yjiG,yjiH,kptA,yjiJ,yjiK,yjiL,yjiM,yjiN,yjiO,yjiPQ,insA-28,insB-28,yjiV,mcrC,mcrB,yjiW,hsdS,hsdM	genes_overlapping=hsdR	locus_tag=[ECB_04179]–[ECB_04216]	locus_tags_inactivated=ECB_04179,ECB_04182,ECB_04183,ECB_04184,ECB_04185,ECB_04186,ECB_04187,ECB_04188,ECB_04189,ECB_04190,ECB_04191,ECB_04192,ECB_04193,ECB_04194,ECB_04195,ECB_04196,ECB_04197,ECB_04198,ECB_04199,ECB_04200,ECB_04201,ECB_04202,ECB_04203,ECB_04204,ECB_04205,ECB_04206,ECB_04207,ECB_04208,ECB_04209,ECB_04210,ECB_04211,ECB_04212,ECB_04213,ECB_04214,ECB_04215	locus_tags_overlapping=ECB_04216	mediated=IS1	mutation_category=large_deletion	position_end=4561282	position_start=4522339	ref_seq=38944-bp
MOB	47	156,165,2214	REL606	4613019	IS150	1	0	gene_name=smp/serB	gene_position=intergenic (-16/-90)	gene_product=hypothetical protein/3-phosphoserine phosphatase	gene_strand=</>	genes_promoter=smp,serB	ins_start=TT	locus_tag=ECB_04263/ECB_04264	locus_tags_promoter=ECB_04263,ECB_04264	mutation_category=mobile_element_insertion	position_end=4613019	position_start=4613019	ref_seq=A	repeat_size=1443
SNP	48	89	REL606	4616538	C	aa_new_seq=S	aa_position=337	aa_ref_seq=Y	codon_new_seq=TCC	codon_number=337	codon_position=2	codon_ref_seq=TAC	gene_name=nadR	gene_position=1010	gene_product=nicotinamide-nucleotide adenylyltransferase	gene_strand=>	genes_overlapping=nadR	locus_tag=ECB_04266	locus_tags_overlapping=ECB_04266	mutation_category=snp_nonsynonymous	position_end=4616538	position_start=4616538	ref_seq=A	snp_type=nonsynonymous	transl_table=11
RA	49	.	REL606	9972	0	T	G	aa_new_seq=T	aa_position=174	aa_ref_seq=N	allele_frequencies=G:1.000e+00	codon_new_seq=ACC	codon_number=174	codon_position=2	codon_ref_seq=AAC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.610e-01	frequency_upper=1.000e+00	gene_name=yaaH	gene_position=521	gene_product=conserved inner membrane protein associated with acetate transport	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00010	major_base=G	major_cov=28/6	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=28/6	new_seq=G	prediction=consensus	ref_cov=0/0	ref_seq=T	score=143.3	snp_type=nonsynonymous	total_cov=28/6	transl_table=11
RA	50	.	REL606	81158	0	A	C	aa_new_seq=A	aa_position=245	aa_ref_seq=E	allele_frequencies=C:1.000e+00	codon_new_seq=GCG	codon_number=245	codon_position=2	codon_ref_seq=GAG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.733e-01	frequency_upper=1.000e+00	gene_name=setA	gene_position=734	gene_product=broad specificity sugar efflux system	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00072	major_base=C	major_cov=17/33	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=17/33	new_seq=C	prediction=consensus	ref_cov=0/0	ref_seq=A	score=207.7	snp_type=nonsynonymous	total_cov=17/33	transl_table=11
RA	51	.	REL606	216480	0	C	T	allele_frequencies=T:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.667e-01	frequency_upper=1.000e+00	gene_name=tilS/rof	gene_position=intergenic (+9/+40)	gene_product=tRNA(Ile)-lysidine synthetase/modulator of Rho-dependent transcription termination	gene_strand=>/<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00186/ECB_00187	major_base=T	major_cov=6/34	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=6/34	prediction=consensus	ref_cov=0/0	score=157.0	snp_type=intergenic	total_cov=6/34
RA	52	.	REL606	247796	0	T	C	aa_new_seq=G	aa_position=27	aa_ref_seq=S	allele_frequencies=A:2.210e-02,C:9.779e-01	codon_new_seq=GGT	codon_number=27	codon_position=1	codon_ref_seq=AGT	fisher_strand_p_value=2.61905e-01	frequency=9.779e-01	frequency_lower=9.175e-01	frequency_upper=9.992e-01	gene_name=fadE	gene_position=79	gene_product=acyl-CoA dehydrogenase	gene_strand=<	ks_quality_p_value=9.28571e-01	locus_tag=ECB_00216	major_base=C	major_cov=10/31	major_frequency=9.779e-01	minor_base=A	minor_cov=1/0	new_cov=10/31	new_seq=C	prediction=consensus	ref_cov=0/0	ref_seq=T	score=170.8	snp_type=nonsynonymous	total_cov=11/31	transl_table=11
RA	53	.	REL606	281923	0	G	T	allele_frequencies=T:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.641e-01	frequency_upper=1.000e+00	gene_name=ykgK/ykgL	gene_position=intergenic (-406/-369)	gene_product=predicted regulator/hypothetical protein	gene_strand=</>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00253/ECB_00254	major_base=T	major_cov=0/37	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=0/37	prediction=consensus	ref_cov=0/0	score=146.5	snp_type=intergenic	total_cov=0/37
RA	54	.	REL606	398061	0	G	C	aa_new_seq=A	aa_position=45	aa_ref_seq=G	allele_frequencies=C:1.000e+00	codon_new_seq=GCC	codon_number=45	codon_position=2	codon_ref_seq=GGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.573e-01	frequency_upper=1.000e+00	gene_name=secF	gene_position=134	gene_product=protein export protein SecF	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00357	major_base=C	major_cov=20/11	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=20/11	new_seq=C	prediction=consensus	ref_cov=0/0	ref_seq=G	score=125.2	snp_type=nonsynonymous	total_cov=20/11	transl_table=11
RA	55	.	REL606	433366	1	.	T	allele_frequencies=T:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.526e-01	frequency_upper=1.000e+00	gene_name=lon/hupB	gene_position=intergenic (+69/-140)	gene_product=DNA-binding ATP-dependent protease La/HU, DNA-binding transcriptional regulator, beta subunit	gene_strand=>/>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00391/ECB_00392	major_base=T	major_cov=20/8	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=20/8	prediction=consensus	ref_cov=0/0	score=91.8	snp_type=intergenic	total_cov=20/8
RA	56	.	REL606	473904	1	.	G	aa_new_seq=P	aa_position=468	aa_ref_seq=A	allele_frequencies=G:1.000e+00	codon_new_seq=CCG	codon_number=468	codon_position=1	codon_ref_seq=GCG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.825e-01	frequency_upper=1.000e+00	gene_name=ybaL	gene_position=1402	gene_product=predicted transporter with NAD(P)-binding Rossmann-fold domain	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00429	major_base=G	major_cov=71/6	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=71/6	new_seq=G	prediction=consensus	ref_cov=0/0	ref_seq=C	score=206.9	snp_type=nonsynonymous	total_cov=71/6	transl_table=11
RA	57	.	REL606	473904	2	.	C	aa_new_seq=?	aa_position=468	aa_ref_seq=A	allele_frequencies=C:1.000e+00	codon_new_seq=NCG	codon_number=468	codon_position=1	codon_ref_seq=GCG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.825e-01	frequency_upper=1.000e+00	gene_name=ybaL	gene_position=1402	gene_product=predicted transporter with NAD(P)-binding Rossmann-fold domain	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00429	major_base=C	major_cov=71/6	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=71/6	new_seq=N	prediction=consensus	ref_cov=0/0	ref_seq=C	score=207.1	snp_type=nonsynonymous	total_cov=71/6	transl_table=11
RA	58	.	REL606	648692	0	C	T	aa_new_seq=H	aa_position=69	aa_ref_seq=R	allele_frequencies=T:1.000e+00	codon_new_seq=CAC	codon_number=69	codon_position=2	codon_ref_seq=CGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.276e-01	frequency_upper=1.000e+00	gene_name=mrdB	gene_position=206	gene_product=cell wall shape-determining protein	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00603	major_base=T	major_cov=12/6	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=12/6	new_seq=T	prediction=consensus	ref_cov=0/0	ref_seq=C	score=69.9	snp_type=nonsynonymous	total_cov=12/6	transl_table=11
RA	59	.	REL606	734488	0	C	T	aa_new_seq=T	aa_position=258	aa_ref_seq=A	allele_frequencies=T:1.000e+00	codon_new_seq=ACT	codon_number=258	codon_position=1	codon_ref_seq=GCT	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.470e-01	frequency_upper=1.000e+00	gene_name=gltA	gene_position=772	gene_product=citrate synthase	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00680	major_base=T	major_cov=8/17	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=8/17	new_seq=T	prediction=consensus	ref_cov=0/0	ref_seq=C	score=94.7	snp_type=nonsynonymous	total_cov=8/17	transl_table=11
RA	60	.	REL606	943475	0	C	T	aa_new_seq=I	aa_position=9	aa_ref_seq=M	allele_frequencies=T:1.000e+00	codon_new_seq=ATA	codon_number=9	codon_position=3	codon_ref_seq=ATG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.842e-01	frequency_upper=1.000e+00	gene_name=infA	gene_position=27	gene_product=translation initiation factor IF-1	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_00888	major_base=T	major_cov=55/30	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=55/30	new_seq=T	prediction=consensus	ref_cov=0/0	ref_seq=C	score=351.4	snp_type=nonsynonymous	total_cov=55/30	transl_table=11
RA	61	.	REL606	1331794	0	C	A	aa_new_seq=K	aa_position=792	aa_ref_seq=T	allele_frequencies=A:1.000e+00	codon_new_seq=AAG	codon_number=792	codon_position=2	codon_ref_seq=ACG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.703e-01	frequency_upper=1.000e+00	gene_name=topA	gene_position=2375	gene_product=DNA topoisomerase I	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_01250	major_base=A	major_cov=41/4	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=41/4	new_seq=A	prediction=consensus	ref_cov=0/0	ref_seq=C	score=177.9	snp_type=nonsynonymous	total_cov=41/4	transl_table=11
RA	62	.	REL606	1607917	0	T	.	allele_frequencies=.:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.620e-01	frequency_upper=1.000e+00	gene_name=ECB_01510	gene_position=coding (16/1320 nt)	gene_product=putative tail component of prophage	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_01510	major_base=.	major_cov=30/5	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=30/5	prediction=consensus	ref_cov=0/0	score=124.6	total_cov=30/5
RA	63	.	REL606	1733343	0	G	A	aa_new_seq=N	aa_position=127	aa_ref_seq=D	allele_frequencies=A:1.000e+00	codon_new_seq=AAT	codon_number=127	codon_position=1	codon_ref_seq=GAT	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.683e-01	frequency_upper=1.000e+00	gene_name=pykF	gene_position=379	gene_product=pyruvate kinase	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_01645	major_base=A	major_cov=25/17	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=25/17	new_seq=A	prediction=consensus	ref_cov=0/0	ref_seq=G	score=165.6	snp_type=nonsynonymous	total_cov=25/17	transl_table=11
RA	64	.	REL606	2333539	1	.	T	allele_frequencies=T:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.697e-01	frequency_upper=1.000e+00	gene_name=ECB_02200/nuoN	gene_position=intergenic (+35/+33)	gene_product=YadA protein/NADH dehydrogenase subunit N	gene_strand=>/<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_02200/ECB_02201	major_base=T	major_cov=20/24	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=20/24	prediction=consensus	ref_cov=0/0	score=139.3	snp_type=intergenic	total_cov=20/24
RA	65	.	REL606	2389878	0	G	T	aa_new_seq=R	aa_position=33	aa_ref_seq=S	allele_frequencies=T:1.000e+00	codon_new_seq=AGA	codon_number=33	codon_position=3	codon_ref_seq=AGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.586e-01	frequency_upper=1.000e+00	gene_name=mepA	gene_position=99	gene_product=penicillin-insensitive murein endopeptidase	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_02253	major_base=T	major_cov=19/13	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=19/13	new_seq=T	prediction=consensus	ref_cov=0/0	ref_seq=G	score=130.8	snp_type=nonsynonymous	total_cov=19/13	transl_table=11
RA	66	.	REL606	2446984	0	A	C	allele_frequencies=C:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.840e-01	frequency_upper=1.000e+00	gene_name=mntH/nupC	gene_position=intergenic (-53/-283)	gene_product=manganese transport protein MntH/nucleoside (except guanosine) transporter	gene_strand=</>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_02301/ECB_02302	major_base=C	major_cov=44/40	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=44/40	prediction=consensus	ref_cov=0/0	score=361.4	snp_type=intergenic	total_cov=44/40
RA	67	.	REL606	2665639	0	A	T	aa_new_seq=Q	aa_position=100	aa_ref_seq=L	allele_frequencies=T:1.000e+00	codon_new_seq=CAG	codon_number=100	codon_position=2	codon_ref_seq=CTG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.787e-01	frequency_upper=1.000e+00	gene_name=rplS	gene_position=299	gene_product=50S ribosomal protein L19	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_02495	major_base=T	major_cov=53/10	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=53/10	new_seq=T	prediction=consensus	ref_cov=0/0	ref_seq=A	score=257.8	snp_type=nonsynonymous	total_cov=53/10	transl_table=11
RA	68	.	REL606	2843036	0	G	A	aa_new_seq=G	aa_position=198	aa_ref_seq=G	allele_frequencies=A:1.000e+00	codon_new_seq=GGT	codon_number=198	codon_position=3	codon_ref_seq=GGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.856e-01	frequency_upper=1.000e+00	gene_name=amiC	gene_position=594	gene_product=N-acetylmuramoyl-L-alanine amidase	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_02665	major_base=A	major_cov=26/76	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=26/76	new_seq=A	prediction=consensus	ref_cov=0/1	ref_seq=G	score=381.4	snp_type=synonymous	total_cov=26/77	transl_table=11
RA	69	.	REL606	2999330	0	G	A	allele_frequencies=A:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=7.629e-01	frequency_upper=1.000e+00	gene_name=yeeP/flu	gene_position=intergenic (+138/-234)	gene_product=b1999; predicted GTP-binding protein/antigen 43 (Ag43) phase-variable biofilm formation autotransporter	gene_strand=>/>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_02799/ECB_02800	major_base=A	major_cov=5/0	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=5/0	prediction=consensus	ref_cov=0/0	score=14.7	snp_type=intergenic	total_cov=5/0
RA	70	.	REL606	3288025	0	T	A	aa_new_seq=L	aa_position=79	aa_ref_seq=Q	allele_frequencies=A:1.000e+00	codon_new_seq=CTA	codon_number=79	codon_position=2	codon_ref_seq=CAA	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.722e-01	frequency_upper=1.000e+00	gene_name=arcB	gene_position=236	gene_product=hybrid sensory histidine kinase in two-component regulatory system with ArcA	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03075	major_base=A	major_cov=36/12	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=36/12	new_seq=A	prediction=consensus	ref_cov=0/0	ref_seq=T	score=193.9	snp_type=nonsynonymous	total_cov=36/12	transl_table=11
RA	71	.	REL606	3339313	0	A	C	aa_new_seq=S	aa_position=51	aa_ref_seq=Y	allele_frequencies=C:1.000e+00	codon_new_seq=TCT	codon_number=51	codon_position=2	codon_ref_seq=TAT	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.769e-01	frequency_upper=1.000e+00	gene_name=fis	gene_position=152	gene_product=DNA-binding protein Fis	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03119	major_base=C	major_cov=23/35	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=23/35	new_seq=C	prediction=consensus	ref_cov=0/0	ref_seq=A	score=246.8	snp_type=nonsynonymous	total_cov=23/35	transl_table=11
RA	72	.	REL606	3401754	0	C	A	aa_new_seq=L	aa_position=78	aa_ref_seq=R	allele_frequencies=A:1.000e+00	codon_new_seq=CTC	codon_number=78	codon_position=2	codon_ref_seq=CGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.641e-01	frequency_upper=1.000e+00	gene_name=rpsG	gene_position=233	gene_product=30S ribosomal protein S7	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03192	major_base=A	major_cov=9/28	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=9/28	new_seq=A	prediction=consensus	ref_cov=0/0	ref_seq=C	score=150.9	snp_type=nonsynonymous	total_cov=9/28	transl_table=11
RA	73	.	REL606	3463900	0	C	T	aa_new_seq=H	aa_position=218	aa_ref_seq=R	allele_frequencies=T:1.000e+00	codon_new_seq=CAC	codon_number=218	codon_position=2	codon_ref_seq=CGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.752e-01	frequency_upper=1.000e+00	gene_name=envZ	gene_position=653	gene_product=osmolarity sensor protein	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03256	major_base=T	major_cov=20/34	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=20/34	new_seq=T	prediction=consensus	ref_cov=0/0	ref_seq=C	score=214.2	snp_type=nonsynonymous	total_cov=20/34	transl_table=11
RA	74	.	REL606	3481820	0	A	G	aa_new_seq=A	aa_position=46	aa_ref_seq=T	allele_frequencies=G:1.000e+00	codon_new_seq=GCC	codon_number=46	codon_position=1	codon_ref_seq=ACC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.346e-01	frequency_upper=1.000e+00	gene_name=malT	gene_position=136	gene_product=transcriptional regulator MalT	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03270	major_base=G	major_cov=9/11	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=9/11	new_seq=G	prediction=consensus	ref_cov=0/0	ref_seq=A	score=80.7	snp_type=nonsynonymous	total_cov=9/11	transl_table=11
RA	75	.	REL606	3488669	0	A	C	aa_new_seq=A	aa_position=180	aa_ref_seq=S	allele_frequencies=C:1.000e+00	codon_new_seq=GCG	codon_number=180	codon_position=1	codon_ref_seq=TCG	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=8.444e-01	frequency_upper=1.000e+00	gene_name=glpR	gene_position=538	gene_product=DNA-binding transcriptional repressor	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03274	major_base=C	major_cov=1/7	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=1/7	new_seq=C	prediction=consensus	ref_cov=0/0	ref_seq=A	score=26.5	snp_type=nonsynonymous	total_cov=1/7	transl_table=11
RA	76	.	REL606	3613023	0	A	C	allele_frequencies=C:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.811e-01	frequency_upper=1.000e+00	gene_name=dctA/yhjK	gene_position=intergenic (-84/+99)	gene_product=C4-dicarboxylate transport protein/predicted diguanylate cyclase	gene_strand=</<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03376/ECB_03377	major_base=C	major_cov=3/68	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=3/68	prediction=consensus	ref_cov=0/0	score=296.4	snp_type=intergenic	total_cov=3/68
RA	77	.	REL606	3893549	0	C	.	allele_frequencies=.:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.272e-01	frequency_upper=1.000e+00	gene_name=kup/insJ-5	gene_position=intergenic (+4/-52)	gene_product=potassium transporter/IS150 hypothetical protein	gene_strand=>/>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03631/ECB_03632	major_base=.	major_cov=4/14	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=4/14	prediction=consensus	ref_cov=0/0	score=39.3	snp_type=intergenic	total_cov=4/14
RA	78	.	REL606	3893550	0	A	.	allele_frequencies=.:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.272e-01	frequency_upper=1.000e+00	gene_name=kup/insJ-5	gene_position=intergenic (+5/-51)	gene_product=potassium transporter/IS150 hypothetical protein	gene_strand=>/>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03631/ECB_03632	major_base=.	major_cov=4/14	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=4/14	prediction=consensus	ref_cov=0/0	score=39.3	snp_type=intergenic	total_cov=4/14
RA	79	.	REL606	3909807	0	G	T	allele_frequencies=T:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.889e-01	frequency_upper=1.000e+00	gene_name=hdfR/yifE	gene_position=intergenic (-40/-79)	gene_product=transcriptional regulator HdfR/hypothetical protein	gene_strand=</>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03642/ECB_03643	major_base=T	major_cov=78/43	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=78/43	prediction=consensus	ref_cov=0/0	score=475.5	snp_type=intergenic	total_cov=78/43
RA	80	.	REL606	3911972	0	T	.	allele_frequencies=.:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.722e-01	frequency_upper=1.000e+00	gene_name=yifB/ilvL	gene_position=intergenic (-173/-150)	gene_product=predicted bifunctional enzyme and transcriptional regulator/ilvG operon leader peptide	gene_strand=</>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03644/ECB_03645	major_base=.	major_cov=20/28	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=20/28	prediction=consensus	ref_cov=0/0	score=233.9	snp_type=intergenic	total_cov=20/28
RA	81	.	REL606	4100183	0	A	G	aa_new_seq=P	aa_position=350	aa_ref_seq=S	allele_frequencies=G:1.000e+00	codon_new_seq=CCT	codon_number=350	codon_position=1	codon_ref_seq=TCT	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.765e-01	frequency_upper=1.000e+00	gene_name=hslU	gene_position=1048	gene_product=ATP-dependent protease ATP-binding subunit	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03816	major_base=G	major_cov=21/36	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=21/36	new_seq=G	prediction=consensus	ref_cov=0/0	ref_seq=A	score=239.8	snp_type=nonsynonymous	total_cov=21/36	transl_table=11
RA	82	.	REL606	4107018	0	T	A	aa_new_seq=P	aa_position=123	aa_ref_seq=P	allele_frequencies=A:1.000e+00	codon_new_seq=CCT	codon_number=123	codon_position=3	codon_ref_seq=CCA	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.819e-01	frequency_upper=1.000e+00	gene_name=ECB_03822	gene_position=369	gene_product=putative outer membrane lipoprotein	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03822	major_base=A	major_cov=29/45	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=29/45	new_seq=A	prediction=consensus	ref_cov=0/0	ref_seq=T	score=305.2	snp_type=synonymous	total_cov=29/45	transl_table=11
RA	83	.	REL606	4180200	0	T	G	allele_frequencies=G:8.438e-01,.:1.562e-01	fisher_strand_p_value=1.04283e-04	frequency=8.438e-01	frequency_lower=7.207e-01	frequency_upper=9.292e-01	gene_name=yjaH	gene_position=coding (23/696 nt)	gene_product=hypothetical protein	gene_strand=>	ks_quality_p_value=5.89718e-01	locus_tag=ECB_03878	major_base=G	major_cov=25/2	major_frequency=8.438e-01	minor_base=.	minor_cov=0/5	new_cov=25/2	prediction=consensus	ref_cov=0/0	score=109.6	total_cov=25/7
RA	84	.	REL606	4201958	0	A	C	aa_new_seq=R	aa_position=201	aa_ref_seq=L	allele_frequencies=C:1.000e+00	codon_new_seq=CGC	codon_number=201	codon_position=2	codon_ref_seq=CTC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.775e-01	frequency_upper=1.000e+00	gene_name=iclR	gene_position=602	gene_product=DNA-binding transcriptional repressor	gene_strand=<	ks_quality_p_value=1.00000e+00	locus_tag=ECB_03890	major_base=C	major_cov=50/20	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=50/20	new_seq=C	prediction=consensus	ref_cov=1/0	ref_seq=A	score=296.7	snp_type=nonsynonymous	total_cov=51/20	transl_table=11
RA	85	.	REL606	4363338	0	C	A	aa_new_seq=G	aa_position=263	aa_ref_seq=G	allele_frequencies=A:1.000e+00	codon_new_seq=GGA	codon_number=263	codon_position=3	codon_ref_seq=GGC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.790e-01	frequency_upper=1.000e+00	gene_name=yjeM	gene_position=789	gene_product=predicted transporter	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_04028	major_base=A	major_cov=36/28	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=36/28	new_seq=A	prediction=consensus	ref_cov=0/0	ref_seq=C	score=254.1	snp_type=synonymous	total_cov=36/28	transl_table=11
RA	86	.	REL606	4431394	0	G	.	allele_frequencies=.:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.743e-01	frequency_upper=1.000e+00	gene_name=ytfN	gene_position=coding (3526/3780 nt)	gene_product=hypothetical protein	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_04092	major_base=.	major_cov=34/18	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=34/18	prediction=consensus	ref_cov=0/0	score=192.6	total_cov=34/18
RA	87	.	REL606	4431395	0	G	.	allele_frequencies=.:1.000e+00	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.743e-01	frequency_upper=1.000e+00	gene_name=ytfN	gene_position=coding (3527/3780 nt)	gene_product=hypothetical protein	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_04092	major_base=.	major_cov=34/18	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=34/18	prediction=consensus	ref_cov=0/0	score=192.6	total_cov=34/18
RA	88	.	REL606	4433347	0	A	G	aa_new_seq=E	aa_position=46	aa_ref_seq=K	allele_frequencies=G:1.000e+00	codon_new_seq=GAA	codon_number=46	codon_position=1	codon_ref_seq=AAA	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.738e-01	frequency_upper=1.000e+00	gene_name=ytfQ	gene_position=136	gene_product=predicted sugar transporter subunit: periplasmic-binding component of ABC superfamily	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_04096	major_base=G	major_cov=13/38	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=13/38	new_seq=G	prediction=consensus	ref_cov=0/0	ref_seq=A	score=210.7	snp_type=nonsynonymous	total_cov=13/38	transl_table=11
RA	89	.	REL606	4616538	0	A	C	aa_new_seq=S	aa_position=337	aa_ref_seq=Y	allele_frequencies=C:1.000e+00	codon_new_seq=TCC	codon_number=337	codon_position=2	codon_ref_seq=TAC	fisher_strand_p_value=1.00000e+00	frequency=1.000e+00	frequency_lower=9.722e-01	frequency_upper=1.000e+00	gene_name=nadR	gene_position=1010	gene_product=nicotinamide-nucleotide adenylyltransferase	gene_strand=>	ks_quality_p_value=1.00000e+00	locus_tag=ECB_04266	major_base=C	major_cov=26/22	major_frequency=1.000e+00	minor_base=N	minor_cov=0/0	new_cov=26/22	new_seq=C	prediction=consensus	ref_cov=0/0	ref_seq=A	score=199.2	snp_type=nonsynonymous	total_cov=26/22	transl_table=11
MC	90	.	REL606	8248	8248	0	0	gene_name=talB	gene_position=coding (13/954 nt)	gene_product=transaldolase B	gene_strand=>	left_inside_cov=0	left_outside_cov=14	locus_tag=ECB_00008	right_inside_cov=0	right_outside_cov=19
MC	91	.	REL606	167429	167449	0	0	gene_name=hrpB/mrcB	gene_position=intergenic (+44/-132)	gene_product=predicted ATP-dependent helicase/penicillin-binding protein 1b	gene_strand=>/>	left_inside_cov=2	left_outside_cov=5	locus_tag=ECB_00147/ECB_00148	right_inside_cov=3	right_outside_cov=13
MC	92	.	REL606	214460	214468	0	0	gene_name=ldcC	gene_position=coding (1940-1948/2142 nt)	gene_product=lysine decarboxylase 2, constitutive	gene_strand=>	left_inside_cov=1	left_outside_cov=15	locus_tag=ECB_00184	right_inside_cov=3	right_outside_cov=7
MC	93	.	REL606	461981	461984	0	0	gene_name=kefA/ybaM	gene_position=intergenic (+16/+193)	gene_product=fused conserved protein/hypothetical protein	gene_strand=>/<	left_inside_cov=2	left_outside_cov=8	locus_tag=ECB_00416/ECB_00417	right_inside_cov=2	right_outside_cov=9
MC	94	.	REL606	465340	465345	0	0	gene_name=dnaX	gene_position=coding (1182-1187/1932 nt)	gene_product=DNA polymerase III subunits gamma and tau	gene_strand=>	left_inside_cov=3	left_outside_cov=8	locus_tag=ECB_00421	right_inside_cov=2	right_outside_cov=8
MC	95	.	REL606	547695	550350	5	0	gene_name=[nmpC]–[ybcU]	gene_product=[nmpC],ybcR,ybcS,ybcT,[ybcU]	left_inside_cov=1	left_outside_cov=5	locus_tag=[ECB_00503]–[ECB_00509]	right_inside_cov=0	right_outside_cov=12
MC	96	.	REL606	558074	558075	0	0	gene_name=ECB_00516	gene_position=coding (11-12/294 nt)	gene_product=conserved hypothetical protein	gene_strand=>	left_inside_cov=0	left_outside_cov=5	locus_tag=ECB_00516	right_inside_cov=0	right_outside_cov=6
MC	97	.	REL606	711474	711478	0	0	gene_name=ybfA/rhsC	gene_position=intergenic (+39/-378)	gene_product=hypothetical protein/rhsC element core protein RshC	gene_strand=>/>	left_inside_cov=0	left_outside_cov=5	locus_tag=ECB_00657/ECB_00658	right_inside_cov=3	right_outside_cov=7
MC	98	.	REL606	929336	929337	0	0	gene_name=hcp	gene_position=coding (1185-1186/1653 nt)	gene_product=hydroxylamine reductase	gene_strand=<	left_inside_cov=0	left_outside_cov=8	locus_tag=ECB_00878	right_inside_cov=4	right_outside_cov=9
MC	99	.	REL606	1177321	1177339	0	0	gene_name=ycfM	gene_position=coding (115-133/642 nt)	gene_product=predicted outer membrane lipoprotein	gene_strand=>	left_inside_cov=3	left_outside_cov=10	locus_tag=ECB_01101	right_inside_cov=0	right_outside_cov=5
MC	100	.	REL606	1177401	1177410	0	0	gene_name=ycfM	gene_position=coding (195-204/642 nt)	gene_product=predicted outer membrane lipoprotein	gene_strand=>	left_inside_cov=3	left_outside_cov=7	locus_tag=ECB_01101	right_inside_cov=4	right_outside_cov=19
MC	101	.	REL606	1270055	1270662	100	91	gene_name=ldrC	gene_product=ldrC	left_inside_cov=2	left_outside_cov=25	locus_tag=[ECB_01193]	right_inside_cov=0	right_outside_cov=12
MC	102	.	REL606	1436155	1436158	0	0	gene_name=ydbH	gene_position=coding (1499-1502/2640 nt)	gene_product=hypothetical protein	gene_strand=>	left_inside_cov=2	left_outside_cov=13	locus_tag=ECB_01353	right_inside_cov=0	right_outside_cov=7
MC	103	.	REL606	1462254	1462319	0	0	gene_name=mokB/trg	gene_position=intergenic (-16/-260)	gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	gene_strand=</>	left_inside_cov=0	left_outside_cov=150	locus_tag=ECB_01377/ECB_01378	right_inside_cov=0	right_outside_cov=23
MC	104	.	REL606	1609173	1615472	3	1	gene_name=ybcW–ECB_01523	gene_product=ybcW,gnsB,ynfN,ECB_01516,cspI,ydfP,ydfQ,ydfR,essQ,ECB_01522,ECB_01523	left_inside_cov=4	left_outside_cov=9	locus_tag=[ECB_01513]–[ECB_01523]	right_inside_cov=4	right_outside_cov=6
MC	105	.	REL606	1881605	1881608	0	0	gene_name=manX/manY	gene_position=intergenic (+7/-53)	gene_product=fused mannose-specific PTS enzymes: IIA component/IIB component/mannose-specific enzyme IIC component of PTS	gene_strand=>/>	left_inside_cov=0	left_outside_cov=8	locus_tag=ECB_01787/ECB_01788	right_inside_cov=2	right_outside_cov=6
MC	106	.	REL606	1985254	1985260	0	0	gene_name=yeeJ	gene_position=coding (2393-2399/7152 nt)	gene_product=adhesin	gene_strand=>	left_inside_cov=0	left_outside_cov=8	locus_tag=ECB_01891	right_inside_cov=0	right_outside_cov=10
MC	107	.	REL606	2024367	2024368	0	0	gene_name=hisB	gene_position=coding (898-899/1068 nt)	gene_product=imidazole glycerol-phosphate dehydratase/histidinol phosphatase	gene_strand=>	left_inside_cov=4	left_outside_cov=9	locus_tag=ECB_01924	right_inside_cov=0	right_outside_cov=11
MC	108	.	REL606	2032710	2055579	0	5	gene_name=[manB]–[cpsG]	gene_product=[manB],manC,insB-14,insA-14,wbbD,wbbC,wzy,wbbB,wbbA,vioB,vioA,wzx,rmlC,rfbA,rfbD,rfbB,galF,wcaM,wcaL,wcaK,wzxC,wcaJ,[cpsG]	left_inside_cov=0	left_outside_cov=8	locus_tag=[ECB_01932]–[ECB_01954]	right_inside_cov=3	right_outside_cov=6
MC	109	.	REL606	2055662	2055694	0	0	gene_name=cpsG	gene_position=coding (403-435/1371 nt)	gene_product=phosphomannomutase	gene_strand=<	left_inside_cov=1	left_outside_cov=7	locus_tag=ECB_01954	right_inside_cov=0	right_outside_cov=6
MC	110	.	REL606	2055729	2055778	9	4	gene_name=cpsG	gene_position=coding (319-368/1371 nt)	gene_product=phosphomannomutase	gene_strand=<	left_inside_cov=0	left_outside_cov=6	locus_tag=ECB_01954	right_inside_cov=1	right_outside_cov=11
MC	111	.	REL606	2055825	2055870	7	0	gene_name=cpsG	gene_position=coding (227-272/1371 nt)	gene_product=phosphomannomutase	gene_strand=<	left_inside_cov=3	left_outside_cov=7	locus_tag=ECB_01954	right_inside_cov=4	right_outside_cov=5
MC	112	.	REL606	2086518	2122425	93	0	gene_name=yegM–[ECB_02013]	gene_product=yegM,yegN,yegO,yegB,baeS,baeR,yegP,yegQ,ogrK,yegZ,ECB_01989,ECB_01990,ECB_01991,ECB_01992,ECB_01993,ECB_01994,ECB_01995,ECB_01996,ECB_01997,ECB_01998,ECB_01999,ECB_02000,ECB_02001,ECB_02002,ECB_02003,ECB_02004,ECB_02005,ECB_02006,ECB_02007,ECB_02008,ECB_02009,ECB_02010,ECB_02011,ECB_02012,[ECB_02013]	left_inside_cov=2	left_outside_cov=12	locus_tag=[ECB_01979]–[ECB_02013]	right_inside_cov=0	right_outside_cov=10
MC	113	.	REL606	2810377	2810383	0	0	gene_name=gudP	gene_position=coding (647-653/1353 nt)	gene_product=predicted D-glucarate transporter	gene_strand=<	left_inside_cov=3	left_outside_cov=11	locus_tag=ECB_02634	right_inside_cov=0	right_outside_cov=5
MC	114	.	REL606	2815226	2815230	0	0	gene_name=yqcD/ygdH	gene_position=intergenic (+101/-7)	gene_product=hypothetical protein/hypothetical protein	gene_strand=>/>	left_inside_cov=0	left_outside_cov=18	locus_tag=ECB_02639/ECB_02640	right_inside_cov=0	right_outside_cov=10
MC	115	.	REL606	2899618	2899621	0	0	gene_name=yqeB	gene_position=coding (374-377/1626 nt)	gene_product=conserved protein with NAD(P)-binding Rossman fold	gene_strand=<	left_inside_cov=0	left_outside_cov=24	locus_tag=ECB_02708	right_inside_cov=0	right_outside_cov=10
MC	116	.	REL606	3015775	3035122	0	0	gene_name=[ECB_02816]–[ECB_02836]	gene_product=[ECB_02816],ECB_02817,ECB_02818,ECB_02819,ECB_02820,ECB_02821,ECB_02822,insB-22,insA-22,ECB_02825,ECB_02826,ECB_02827,ECB_02828,yghD,yghE,ECB_02831,ECB_02832,ECB_02833,ECB_02834,ECB_02835,[ECB_02836]	left_inside_cov=0	left_outside_cov=8	locus_tag=[ECB_02816]–[ECB_02836]	right_inside_cov=1	right_outside_cov=76
MC	117	.	REL606	3042914	3042917	0	0	gene_name=yghJ	gene_position=coding (3087-3090/4554 nt)	gene_product=predicted inner membrane lipoprotein	gene_strand=<	left_inside_cov=0	left_outside_cov=10	locus_tag=ECB_02842	right_inside_cov=4	right_outside_cov=21
MC	118	.	REL606	3074442	3074442	0	0	gene_name=hybE	gene_position=coding (445/489 nt)	gene_product=hydrogenase 2-specific chaperone	gene_strand=<	left_inside_cov=0	left_outside_cov=17	locus_tag=ECB_02868	right_inside_cov=0	right_outside_cov=5
MC	119	.	REL606	3091832	3091838	0	0	gene_name=yqhG	gene_position=coding (11-17/927 nt)	gene_product=hypothetical protein	gene_strand=>	left_inside_cov=4	left_outside_cov=9	locus_tag=ECB_02886	right_inside_cov=4	right_outside_cov=7
MC	120	.	REL606	3162518	3162518	0	0	gene_name=ygjK	gene_position=coding (814/2352 nt)	gene_product=predicted glycosyl hydrolase	gene_strand=>	left_inside_cov=0	left_outside_cov=10	locus_tag=ECB_02949	right_inside_cov=0	right_outside_cov=20
MC	121	.	REL606	3260565	3260570	0	0	gene_name=hflB	gene_position=coding (1600-1605/1935 nt)	gene_product=protease, ATP-dependent zinc-metallo	gene_strand=<	left_inside_cov=4	left_outside_cov=62	locus_tag=ECB_03043	right_inside_cov=0	right_outside_cov=59
MC	122	.	REL606	3317226	3317226	0	0	gene_name=yhcR	gene_position=coding (9/204 nt)	gene_product=membrane protein of efflux system	gene_strand=<	left_inside_cov=0	left_outside_cov=5	locus_tag=ECB_03102	right_inside_cov=0	right_outside_cov=5
MC	123	.	REL606	3409799	3409802	0	0	gene_name=yheS	gene_position=coding (606-609/1914 nt)	gene_product=fused predicted transporter subunits of ABC superfamily: ATP-binding components	gene_strand=>	left_inside_cov=1	left_outside_cov=10	locus_tag=ECB_03203	right_inside_cov=0	right_outside_cov=16
MC	124	.	REL606	3511244	3511244	0	0	gene_name=yhhX	gene_position=coding (1015/1038 nt)	gene_product=predicted oxidoreductase with NAD(P)-binding Rossmann-fold domain	gene_strand=<	left_inside_cov=0	left_outside_cov=44	locus_tag=ECB_03291	right_inside_cov=0	right_outside_cov=50
MC	125	.	REL606	3549944	3550087	4	124	gene_name=rhsB	gene_position=coding (65-208/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=4	left_outside_cov=7	locus_tag=ECB_03331	right_inside_cov=0	right_outside_cov=9
MC	126	.	REL606	3550464	3550482	4	0	gene_name=rhsB	gene_position=coding (585-603/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=0	left_outside_cov=6	locus_tag=ECB_03331	right_inside_cov=4	right_outside_cov=5
MC	127	.	REL606	3551294	3551296	0	0	gene_name=rhsB	gene_position=coding (1415-1417/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=0	left_outside_cov=8	locus_tag=ECB_03331	right_inside_cov=0	right_outside_cov=10
MC	128	.	REL606	3551332	3551338	0	0	gene_name=rhsB	gene_position=coding (1453-1459/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=0	left_outside_cov=12	locus_tag=ECB_03331	right_inside_cov=0	right_outside_cov=7
MC	129	.	REL606	3552258	3552306	0	18	gene_name=rhsB	gene_position=coding (2379-2427/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=2	left_outside_cov=11	locus_tag=ECB_03331	right_inside_cov=3	right_outside_cov=6
MC	130	.	REL606	3552373	3552396	0	0	gene_name=rhsB	gene_position=coding (2494-2517/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=0	left_outside_cov=10	locus_tag=ECB_03331	right_inside_cov=4	right_outside_cov=7
MC	131	.	REL606	3552428	3552447	3	8	gene_name=rhsB	gene_position=coding (2549-2568/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=4	left_outside_cov=7	locus_tag=ECB_03331	right_inside_cov=4	right_outside_cov=6
MC	132	.	REL606	3552535	3552541	0	2	gene_name=rhsB	gene_position=coding (2656-2662/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=3	left_outside_cov=10	locus_tag=ECB_03331	right_inside_cov=3	right_outside_cov=5
MC	133	.	REL606	3552685	3552713	14	6	gene_name=rhsB	gene_position=coding (2806-2834/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=1	left_outside_cov=10	locus_tag=ECB_03331	right_inside_cov=0	right_outside_cov=11
MC	134	.	REL606	3553235	3553254	15	0	gene_name=rhsB	gene_position=coding (3356-3375/4236 nt)	gene_product=rhsB element core protein RshB	gene_strand=>	left_inside_cov=4	left_outside_cov=5	locus_tag=ECB_03331	right_inside_cov=0	right_outside_cov=8
MC	135	.	REL606	3577451	3577460	0	0	gene_name=gor	gene_position=coding (463-472/1353 nt)	gene_product=glutathione reductase	gene_strand=>	left_inside_cov=0	left_outside_cov=15	locus_tag=ECB_03349	right_inside_cov=4	right_outside_cov=6
MC	136	.	REL606	3719710	3719719	0	0	gene_name=lldP	gene_position=coding (1502-1511/1656 nt)	gene_product=L-lactate permease	gene_strand=>	left_inside_cov=0	left_outside_cov=10	locus_tag=ECB_03461	right_inside_cov=0	right_outside_cov=5
MC	137	.	REL606	3720932	3720937	0	0	gene_name=lldD	gene_position=coding (296-301/1191 nt)	gene_product=L-lactate dehydrogenase, FMN-linked	gene_strand=>	left_inside_cov=1	left_outside_cov=17	locus_tag=ECB_03463	right_inside_cov=0	right_outside_cov=10
MC	138	.	REL606	3741958	3742148	5	0	gene_name=[waaT]	gene_product=[waaT]	left_inside_cov=1	left_outside_cov=5	locus_tag=[ECB_03483]	right_inside_cov=0	right_outside_cov=6
MC	139	.	REL606	3868895	3868904	0	0	gene_name=pstB/pstA	gene_position=intergenic (-162/+12)	gene_product=phosphate transporter subunit/phosphate transporter subunit	gene_strand=</<	left_inside_cov=0	left_outside_cov=6	locus_tag=ECB_03609/ECB_03610	right_inside_cov=0	right_outside_cov=18
MC	140	.	REL606	3869190	3869195	0	0	gene_name=pstA	gene_position=coding (612-617/891 nt)	gene_product=phosphate transporter subunit	gene_strand=<	left_inside_cov=0	left_outside_cov=5	locus_tag=ECB_03610	right_inside_cov=2	right_outside_cov=9
MC	141	.	REL606	3894997	3901454	0	0	gene_name=rbsD–[yieO]	gene_product=rbsD,rbsA,rbsC,rbsB,rbsK,rbsR,[yieO]	left_inside_cov=3	left_outside_cov=100	locus_tag=[ECB_03634]–[ECB_03640]	right_inside_cov=0	right_outside_cov=9
MC	142	.	REL606	4017747	4017769	8	4	gene_name=rrlA	gene_position=noncoding (1856-1878/2904 nt)	gene_product=23S ribosomal RNA	gene_strand=>	left_inside_cov=0	left_outside_cov=6	locus_tag=ECB_r00015	right_inside_cov=0	right_outside_cov=20
MC	143	.	REL606	4046095	4046109	0	0	gene_name=yihQ	gene_position=coding (1389-1403/2004 nt)	gene_product=alpha-glucosidase	gene_strand=<	left_inside_cov=4	left_outside_cov=5	locus_tag=ECB_03763	right_inside_cov=4	right_outside_cov=6
MC	144	.	REL606	4091676	4091679	0	0	gene_name=yiiQ	gene_position=coding (18-21/600 nt)	gene_product=hypothetical protein	gene_strand=<	left_inside_cov=2	left_outside_cov=6	locus_tag=ECB_03805	right_inside_cov=0	right_outside_cov=11
MC	145	.	REL606	4110233	4110237	0	0	gene_name=metL	gene_position=coding (292-296/2433 nt)	gene_product=bifunctional aspartate kinase II/homoserine dehydrogenase II	gene_strand=>	left_inside_cov=0	left_outside_cov=11	locus_tag=ECB_03826	right_inside_cov=3	right_outside_cov=17
MC	146	.	REL606	4355422	4355430	0	0	gene_name=ecnB/sugE	gene_position=intergenic (+12/-156)	gene_product=entericidin B membrane lipoprotein/multidrug efflux system protein	gene_strand=>/>	left_inside_cov=0	left_outside_cov=9	locus_tag=ECB_04019/ECB_04020	right_inside_cov=0	right_outside_cov=6
MC	147	.	REL606	4507891	4507893	0	0	gene_name=sgcA	gene_position=coding (226-228/432 nt)	gene_product=predicted phosphotransferase enzyme IIA component	gene_strand=<	left_inside_cov=0	left_outside_cov=29	locus_tag=ECB_04167	right_inside_cov=2	right_outside_cov=5
MC	148	.	REL606	4522279	4561282	60	0	gene_name=[insA-27]–[hsdR]	gene_product=[insA-27],fimB,fimE,fimA,fimI,fimC,fimD,fimF,fimG,fimH,gntP,uxuA,uxuB,uxuR,yjiC,yjiD,yjiE,iadA,yjiG,yjiH,kptA,yjiJ,yjiK,yjiL,yjiM,yjiN,yjiO,yjiPQ,insA-28,insB-28,yjiV,mcrC,mcrB,yjiW,hsdS,hsdM,[hsdR]	left_inside_cov=2	left_outside_cov=8	locus_tag=[ECB_04181]–[ECB_04216]	right_inside_cov=0	right_outside_cov=50
JC	149	.	REL606	1	1	REL606	4629812	-1	0	alignment_overlap=0	coverage_minus=42	coverage_plus=57	flanking_left=36	flanking_right=36	frequency=NA	frequency_lower=NA	frequency_upper=NA	ignore=CIRCULAR_CHROMOSOME	junction_effective_depth=98.99	junction_possible_overlap_registers=32	junction_possible_overlap_registers_before_trimming=34	key=REL606__1__1__REL606__4629812__-1__0____36__36__0__0	max_left=33	max_left_minus=28	max_left_plus=33	max_min_left=13	max_min_left_minus=13	max_min_left_plus=0	max_min_right=15	max_min_right_minus=15	max_min_right_plus=15	max_pos_hash_score=68	max_right=23	max_right_minus=23	max_right_plus=15	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=1.47	new_junction_read_count=99	new_junction_reference_weighted_read_count=0.52	new_junction_weighted_read_count=98.48	pos_hash_score=14	prediction=unknown	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=–/thrL	side_1_gene_position=intergenic (–/-189)	side_1_gene_product=–/thr operon leader peptide	side_1_gene_strand=–/>	side_1_locus_tag=–/ECB_00001	side_1_overlap=0	side_1_possible_overlap_registers=0	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=lasT/–	side_2_gene_position=intergenic (+24/–)	side_2_gene_product=predicted rRNA methyltransferase/–	side_2_gene_strand=>/–	side_2_locus_tag=ECB_04279/–	side_2_overlap=0	side_2_possible_overlap_registers=0	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=99
JC	150	.	REL606	15386	1	REL606	3517313	-1	0	alignment_overlap=3	coverage_minus=28	coverage_plus=46	flanking_left=36	flanking_right=36	frequency=8.993e-01	frequency_lower=8.242e-01	frequency_upper=9.496e-01	junction_effective_depth=77.00	junction_mixture_iterations=1	junction_possible_overlap_registers=28	junction_possible_overlap_registers_before_trimming=31	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=2	key=REL606__590715__1__REL606__3517316__-1__3____36__36__1__0	max_left=28	max_left_minus=28	max_left_plus=26	max_min_left=15	max_min_left_minus=15	max_min_left_plus=8	max_min_right=14	max_min_right_minus=5	max_min_right_plus=14	max_pos_hash_score=58	max_right=31	max_right_minus=22	max_right_plus=31	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=1.17	new_junction_read_count=69	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=69.00	pos_hash_score=12	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS186	side_1_gene_position=noncoding (1/1343 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=3	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.13	side_2_gene_name=ggt	side_2_gene_position=coding (187/1743 nt)	side_2_gene_product=gamma-glutamyltranspeptidase periplasmic precursor	side_2_gene_strand=<	side_2_locus_tag=ECB_03296	side_2_overlap=0	side_2_possible_overlap_registers=29	side_2_possible_overlap_registers_before_trimming=31	side_2_read_count=8	side_2_redundant=0	side_2_weighted_read_count=8.00	total_non_overlap_reads=74
JC	151	.	REL606	16990	1	REL606	2774435	1	0	alignment_overlap=2	coverage_minus=18	coverage_plus=88	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.680e-01	frequency_upper=1.000e+00	junction_effective_depth=92.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=32	key=REL606__16990__1__REL606__2774433__1__2____36__36__0__0	max_left=33	max_left_minus=33	max_left_plus=29	max_min_left=16	max_min_left_minus=0	max_min_left_plus=16	max_min_right=17	max_min_right_minus=6	max_min_right_plus=17	max_pos_hash_score=64	max_right=25	max_right_minus=6	max_right_plus=25	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=1.46	new_junction_read_count=92	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=92.00	pos_hash_score=12	prediction=consensus	read_count_offset=3	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=mokC/nhaA	side_1_gene_position=intergenic (-32/-498)	side_1_gene_product=regulatory protein for HokC, overlaps CDS of hokC/pH-dependent sodium/proton antiporter	side_1_gene_strand=</>	side_1_locus_tag=ECB_00017/ECB_00018	side_1_overlap=2	side_1_possible_overlap_registers=29	side_1_possible_overlap_registers_before_trimming=31	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=<	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=0	side_2_weighted_read_count=NA	total_non_overlap_reads=106
JC	152	.	REL606	16992	-1	REL606	664688	1	0	alignment_overlap=0	coverage_minus=24	coverage_plus=10	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=8.671e-01	frequency_upper=1.000e+00	junction_effective_depth=21.00	junction_mixture_iterations=1	junction_possible_overlap_registers=32	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=52	junction_tied_reads_resolved=5	junction_tied_registers=1	key=REL606__16992__-1__REL606__2775877__-1__0____36__36__0__1	max_left=34	max_left_minus=34	max_left_plus=26	max_min_left=14	max_min_left_minus=14	max_min_left_plus=12	max_min_right=17	max_min_right_minus=17	max_min_right_plus=12	max_pos_hash_score=66	max_right=35	max_right_minus=35	max_right_plus=30	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=0.31	new_junction_read_count=21	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=21.00	pos_hash_score=12	prediction=consensus	read_count_offset=3	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=mokC/nhaA	side_1_gene_position=intergenic (-34/-496)	side_1_gene_product=regulatory protein for HokC, overlaps CDS of hokC/pH-dependent sodium/proton antiporter	side_1_gene_strand=</>	side_1_locus_tag=ECB_00017/ECB_00018	side_1_overlap=0	side_1_possible_overlap_registers=29	side_1_possible_overlap_registers_before_trimming=31	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=34
JC	153	.	REL606	120404	1	REL606	1520474	-1	-4	alignment_overlap=-4	coverage_minus=4	coverage_plus=0	flanking_left=36	flanking_right=36	frequency=4.432e-02	frequency_lower=1.610e-02	frequency_upper=9.576e-02	junction_effective_depth=97.50	junction_mixture_iterations=2	junction_possible_overlap_registers=27	junction_possible_overlap_registers_before_trimming=30	key=REL606__120404__1__REL606__1520474__-1__-4__TCGC__36__36__0__0	max_left=18	max_left_minus=18	max_left_plus=0	max_min_left=0	max_min_left_minus=0	max_min_left_plus=0	max_min_right=14	max_min_right_minus=14	max_min_right_plus=0	max_pos_hash_score=60	max_right=14	max_right_minus=14	max_right_plus=0	neg_log10_pos_hash_p_value=1.2	new_junction_coverage=0.07	new_junction_read_count=4	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=4.00	pos_hash_score=3	prediction=polymorphism	reject=FREQUENCY_CUTOFF	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=2.47	side_1_gene_name=ppdD/nadC	side_1_gene_position=intergenic (-51/+152)	side_1_gene_product=predicted major pilin subunit/nicotinate-nucleotide pyrophosphorylase	side_1_gene_strand=</<	side_1_locus_tag=ECB_00107/ECB_00108	side_1_overlap=0	side_1_possible_overlap_registers=30	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=156	side_1_redundant=0	side_1_weighted_read_count=156.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.57	side_2_gene_name=yddG	side_2_gene_position=coding (789/825 nt)	side_2_gene_product=predicted methyl viologen efflux pump	side_2_gene_strand=<	side_2_locus_tag=ECB_01431	side_2_overlap=0	side_2_possible_overlap_registers=26	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=31	side_2_redundant=0	side_2_weighted_read_count=31.00	total_non_overlap_reads=4	unique_read_sequence=TCGC
JC	154	.	REL606	546191	1	REL606	1194382	-1	0	alignment_overlap=1	coverage_minus=35	coverage_plus=22	flanking_left=36	flanking_right=36	frequency=9.466e-01	frequency_lower=8.713e-01	frequency_upper=9.844e-01	junction_effective_depth=60.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=3	junction_tied_reads_resolved=0	junction_tied_registers=2	key=REL606__546190__1__REL606__546932__1__1____36__36__0__1	max_left=30	max_left_minus=29	max_left_plus=30	max_min_left=16	max_min_left_minus=16	max_min_left_plus=0	max_min_right=13	max_min_right_minus=9	max_min_right_plus=13	max_pos_hash_score=62	max_right=21	max_right_minus=21	max_right_plus=13	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=0.90	new_junction_read_count=57	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=57.00	pos_hash_score=11	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.05	side_1_gene_name=ybcQ	side_1_gene_position=coding (346/384 nt)	side_1_gene_product=predicted antitermination protein	side_1_gene_strand=>	side_1_locus_tag=ECB_00502	side_1_overlap=0	side_1_possible_overlap_registers=28	side_1_possible_overlap_registers_before_trimming=33	side_1_read_count=3	side_1_redundant=0	side_1_weighted_read_count=3.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS1	side_2_gene_position=noncoding (768/768 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=1	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=57
JC	155	.	REL606	643364	-1	REL606	664688	1	0	alignment_overlap=1	coverage_minus=13	coverage_plus=44	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=8.827e-01	frequency_upper=1.000e+00	junction_effective_depth=24.00	junction_mixture_iterations=1	junction_possible_overlap_registers=25	junction_possible_overlap_registers_before_trimming=33	key=REL606__643365__-1__REL606__664688__1__1____36__36__0__1	max_left=31	max_left_minus=31	max_left_plus=31	max_min_left=16	max_min_left_minus=16	max_min_left_plus=6	max_min_right=16	max_min_right_minus=16	max_min_right_plus=8	max_pos_hash_score=66	max_right=31	max_right_minus=23	max_right_plus=31	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=0.46	new_junction_read_count=24	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=24.00	pos_hash_score=12	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=ybeF	side_1_gene_position=coding (598/954 nt)	side_1_gene_product=predicted DNA-binding transcriptional regulator	side_1_gene_strand=<	side_1_locus_tag=ECB_00598	side_1_overlap=0	side_1_possible_overlap_registers=24	side_1_possible_overlap_registers_before_trimming=33	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=1	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=57
JC	156	.	REL606	664686	1	REL606	4613019	-1	0	alignment_overlap=0	coverage_minus=18	coverage_plus=85	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.618e-01	frequency_upper=1.000e+00	junction_effective_depth=77.00	junction_mixture_iterations=1	junction_possible_overlap_registers=28	junction_possible_overlap_registers_before_trimming=34	key=REL606__664686__1__REL606__4613019__-1__0____36__36__1__0	max_left=35	max_left_minus=33	max_left_plus=35	max_min_left=14	max_min_left_minus=14	max_min_left_plus=10	max_min_right=15	max_min_right_minus=3	max_min_right_plus=15	max_pos_hash_score=68	max_right=33	max_right_minus=24	max_right_plus=33	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.31	new_junction_read_count=77	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=77.00	pos_hash_score=16	prediction=consensus	read_count_offset=0	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=gltL/insJ-2	side_1_gene_position=intergenic (-77/-49)	side_1_gene_product=ATP-binding protein of glutamate/aspartate transport system; b0652_1/IS150 hypothetical protein	side_1_gene_strand=</>	side_1_locus_tag=ECB_00618/ECB_00619	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=smp/serB	side_2_gene_position=intergenic (-16/-90)	side_2_gene_product=hypothetical protein/3-phosphoserine phosphatase	side_2_gene_strand=</>	side_2_locus_tag=ECB_04263/ECB_04264	side_2_overlap=0	side_2_possible_overlap_registers=30	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=103
JC	157	.	REL606	664688	1	REL606	1451972	1	0	alignment_overlap=2	coverage_minus=35	coverage_plus=27	flanking_left=36	flanking_right=36	frequency=9.653e-01	frequency_lower=8.759e-01	frequency_upper=9.961e-01	junction_effective_depth=42.00	junction_mixture_iterations=1	junction_possible_overlap_registers=28	junction_possible_overlap_registers_before_trimming=32	junction_tied_reads_ambiguous=8	junction_tied_reads_resolved=7	junction_tied_registers=1	key=REL606__664688__1__REL606__1451970__1__2____36__36__1__0	max_left=31	max_left_minus=29	max_left_plus=31	max_min_left=13	max_min_left_minus=10	max_min_left_plus=13	max_min_right=12	max_min_right_minus=12	max_min_right_plus=4	max_pos_hash_score=62	max_right=32	max_right_minus=31	max_right_plus=32	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=0.69	new_junction_read_count=41	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=41.00	pos_hash_score=12	prediction=consensus	read_count_offset=3	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=2	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.02	side_2_gene_name=acpD	side_2_gene_position=coding (220/606 nt)	side_2_gene_product=acyl carrier protein phosphodiesterase	side_2_gene_strand=<	side_2_locus_tag=ECB_01367	side_2_overlap=0	side_2_possible_overlap_registers=19	side_2_possible_overlap_registers_before_trimming=29	side_2_read_count=1	side_2_redundant=0	side_2_weighted_read_count=1.00	total_non_overlap_reads=62
JC	158	.	REL606	664688	1	REL606	1462320	1	0	alignment_overlap=2	coverage_minus=7	coverage_plus=14	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=8.609e-01	frequency_upper=1.000e+00	junction_effective_depth=20.00	junction_mixture_iterations=1	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=32	junction_tied_reads_ambiguous=8	junction_tied_reads_resolved=1	junction_tied_registers=2	key=REL606__664688__1__REL606__1462318__1__2____36__36__1__0	max_left=30	max_left_minus=28	max_left_plus=30	max_min_left=14	max_min_left_minus=11	max_min_left_plus=14	max_min_right=14	max_min_right_minus=5	max_min_right_plus=14	max_pos_hash_score=60	max_right=23	max_right_minus=23	max_right_plus=18	neg_log10_pos_hash_p_value=0.3	new_junction_coverage=0.33	new_junction_read_count=20	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=20.00	pos_hash_score=9	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=2	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=mokB/trg	side_2_gene_position=intergenic (-82/-259)	side_2_gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	side_2_gene_strand=</>	side_2_locus_tag=ECB_01377/ECB_01378	side_2_overlap=0	side_2_possible_overlap_registers=27	side_2_possible_overlap_registers_before_trimming=32	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=21
JC	159	.	REL606	664688	1	REL606	1729051	1	0	alignment_overlap=2	coverage_minus=32	coverage_plus=45	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.592e-01	frequency_upper=1.000e+00	junction_effective_depth=72.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=32	junction_tied_reads_ambiguous=16	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__664688__1__REL606__1729049__1__2____36__36__1__0	max_left=28	max_left_minus=28	max_left_plus=24	max_min_left=15	max_min_left_minus=10	max_min_left_plus=15	max_min_right=11	max_min_right_minus=6	max_min_right_plus=11	max_pos_hash_score=62	max_right=33	max_right_minus=22	max_right_plus=33	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=1.14	new_junction_read_count=72	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=72.00	pos_hash_score=12	prediction=consensus	read_count_offset=4	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=2	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=ydhV	side_2_gene_position=coding (2047/2103 nt)	side_2_gene_product=predicted oxidoreductase	side_2_gene_strand=<	side_2_locus_tag=ECB_01642	side_2_overlap=0	side_2_possible_overlap_registers=24	side_2_possible_overlap_registers_before_trimming=28	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=77
JC	160	.	REL606	666130	-1	REL606	1047818	1	0	alignment_overlap=1	coverage_minus=60	coverage_plus=32	flanking_left=36	flanking_right=36	frequency=9.765e-01	frequency_lower=9.286e-01	frequency_upper=9.957e-01	junction_effective_depth=87.00	junction_mixture_iterations=3	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=39	junction_tied_reads_resolved=9	junction_tied_registers=2	key=REL606__666130__-1__REL606__1047817__1__1____36__36__1__0	low_quality_side_expected_read_count=1.2	low_quality_side_read_count=1	max_left=34	max_left_minus=32	max_left_plus=34	max_min_left=17	max_min_left_minus=17	max_min_left_plus=12	max_min_right=17	max_min_right_minus=17	max_min_right_plus=16	max_pos_hash_score=62	max_right=29	max_right_minus=22	max_right_plus=29	neg_log10_pos_hash_p_value=0.0	new_junction_coverage=1.34	new_junction_read_count=85	new_junction_reference_weighted_read_count=0.05	new_junction_weighted_read_count=84.95	pos_hash_score=19	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=1	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.03	side_2_gene_name=yccK/yccA	side_2_gene_position=intergenic (-59/+32)	side_2_gene_product=predicted sulfite reductase subunit/inner membrane protein	side_2_gene_strand=</<	side_2_locus_tag=ECB_00973/ECB_00974	side_2_overlap=0	side_2_possible_overlap_registers=30	side_2_possible_overlap_registers_before_trimming=33	side_2_read_count=2	side_2_redundant=0	side_2_weighted_read_count=2.00	total_non_overlap_reads=92
JC	161	.	REL606	666130	-1	REL606	1451974	-1	0	alignment_overlap=0	coverage_minus=41	coverage_plus=14	flanking_left=36	flanking_right=36	frequency=9.784e-01	frequency_lower=9.084e-01	frequency_upper=9.985e-01	junction_effective_depth=52.00	junction_mixture_iterations=1	junction_possible_overlap_registers=27	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__666130__-1__REL606__1451974__-1__0____36__36__1__0	max_left=31	max_left_minus=31	max_left_plus=13	max_min_left=16	max_min_left_minus=16	max_min_left_plus=13	max_min_right=18	max_min_right_minus=18	max_min_right_plus=0	max_pos_hash_score=66	max_right=31	max_right_minus=21	max_right_plus=31	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=0.90	new_junction_read_count=51	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=51.00	pos_hash_score=14	prediction=consensus	read_count_offset=3	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.02	side_2_gene_name=acpD	side_2_gene_position=coding (218/606 nt)	side_2_gene_product=acyl carrier protein phosphodiesterase	side_2_gene_strand=<	side_2_locus_tag=ECB_01367	side_2_overlap=0	side_2_possible_overlap_registers=24	side_2_possible_overlap_registers_before_trimming=31	side_2_read_count=1	side_2_redundant=0	side_2_weighted_read_count=1.00	total_non_overlap_reads=55
JC	162	.	REL606	666130	-1	REL606	1462253	-1	0	alignment_overlap=0	coverage_minus=45	coverage_plus=103	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.767e-01	frequency_upper=1.000e+00	junction_effective_depth=127.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=39	junction_tied_reads_resolved=28	junction_tied_registers=3	key=REL606__666130__-1__REL606__1462253__-1__0____36__36__1__0	max_left=35	max_left_minus=31	max_left_plus=35	max_min_left=17	max_min_left_minus=17	max_min_left_plus=16	max_min_right=16	max_min_right_minus=6	max_min_right_plus=16	max_pos_hash_score=64	max_right=28	max_right_minus=23	max_right_plus=28	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=2.01	new_junction_read_count=127	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=127.00	pos_hash_score=17	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=mokB/trg	side_2_gene_position=intergenic (-15/-326)	side_2_gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	side_2_gene_strand=</>	side_2_locus_tag=ECB_01377/ECB_01378	side_2_overlap=0	side_2_possible_overlap_registers=31	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=148
JC	163	.	REL606	666130	-1	REL606	1651966	1	0	alignment_overlap=0	coverage_minus=76	coverage_plus=38	flanking_left=36	flanking_right=36	frequency=9.060e-01	frequency_lower=8.492e-01	frequency_upper=9.464e-01	junction_effective_depth=117.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__666130__-1__REL606__1651966__1__0____36__36__1__0	max_left=31	max_left_minus=31	max_left_plus=31	max_min_left=17	max_min_left_minus=17	max_min_left_plus=8	max_min_right=18	max_min_right_minus=15	max_min_right_plus=18	max_pos_hash_score=66	max_right=31	max_right_minus=31	max_right_plus=26	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.68	new_junction_read_count=106	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=106.00	pos_hash_score=18	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.17	side_2_gene_name=ydgG	side_2_gene_position=coding (859/1035 nt)	side_2_gene_product=predicted inner membrane protein	side_2_gene_strand=>	side_2_locus_tag=ECB_01570	side_2_overlap=0	side_2_possible_overlap_registers=30	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=11	side_2_redundant=0	side_2_weighted_read_count=11.00	total_non_overlap_reads=114
JC	164	.	REL606	666130	-1	REL606	2086596	-1	0	alignment_overlap=0	coverage_minus=66	coverage_plus=69	flanking_left=36	flanking_right=36	frequency=NA	frequency_lower=NA	frequency_upper=NA	junction_effective_depth=132.07	junction_possible_overlap_registers=32	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=28	junction_tied_reads_resolved=1	junction_tied_registers=1	key=REL606__666130__-1__REL606__2086596__-1__0____36__36__1__1	low_quality_side_expected_read_count=1.7	low_quality_side_read_count=1	max_left=35	max_left_minus=31	max_left_plus=35	max_min_left=17	max_min_left_minus=17	max_min_left_plus=4	max_min_right=12	max_min_right_minus=12	max_min_right_plus=10	max_pos_hash_score=66	max_right=33	max_right_minus=21	max_right_plus=33	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.97	new_junction_read_count=133	new_junction_reference_weighted_read_count=0.97	new_junction_weighted_read_count=132.03	pos_hash_score=16	prediction=unknown	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=yegL/yegM	side_2_gene_position=intergenic (-1017/-528)	side_2_gene_product=hypothetical protein/multidrug efflux system, subunit A	side_2_gene_strand=</>	side_2_locus_tag=ECB_01978/ECB_01979	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=135
JC	165	.	REL606	666130	-1	REL606	4613020	1	0	alignment_overlap=1	coverage_minus=64	coverage_plus=30	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.676e-01	frequency_upper=1.000e+00	junction_effective_depth=91.00	junction_mixture_iterations=1	junction_possible_overlap_registers=31	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=28	junction_tied_reads_resolved=3	junction_tied_registers=1	key=REL606__3894996__-1__REL606__4613019__1__1____36__36__1__0	max_left=34	max_left_minus=31	max_left_plus=34	max_min_left=16	max_min_left_minus=16	max_min_left_plus=13	max_min_right=13	max_min_right_minus=13	max_min_right_plus=13	max_pos_hash_score=64	max_right=29	max_right_minus=22	max_right_plus=29	neg_log10_pos_hash_p_value=0.0	new_junction_coverage=1.39	new_junction_read_count=91	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=91.00	pos_hash_score=19	prediction=consensus	read_count_offset=0	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=1	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=smp/serB	side_2_gene_position=intergenic (-17/-89)	side_2_gene_product=hypothetical protein/3-phosphoserine phosphatase	side_2_gene_strand=</>	side_2_locus_tag=ECB_04263/ECB_04264	side_2_overlap=0	side_2_possible_overlap_registers=30	side_2_possible_overlap_registers_before_trimming=33	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=94
JC	166	.	REL606	816050	1	REL606	818967	-1	0	alignment_overlap=0	coverage_minus=10	coverage_plus=0	flanking_left=36	flanking_right=36	frequency=1.777e-01	frequency_lower=1.004e-01	frequency_upper=2.814e-01	junction_effective_depth=57.50	junction_mixture_iterations=1	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=34	key=REL606__816050__1__REL606__818967__-1__0____36__36__0__0	max_left=14	max_left_minus=14	max_left_plus=0	max_min_left=14	max_min_left_minus=14	max_min_left_plus=0	max_min_right=0	max_min_right_minus=0	max_min_right_plus=0	max_pos_hash_score=68	max_right=22	max_right_minus=22	max_right_plus=0	neg_log10_pos_hash_p_value=1.4	new_junction_coverage=0.16	new_junction_read_count=10	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=10.00	pos_hash_score=3	prediction=polymorphism	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=1.13	side_1_gene_name=ybhO	side_1_gene_position=coding (315/1242 nt)	side_1_gene_product=cardiolipin synthase 2	side_1_gene_strand=<	side_1_locus_tag=ECB_00756	side_1_overlap=0	side_1_possible_overlap_registers=29	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=69	side_1_redundant=0	side_1_weighted_read_count=69.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.39	side_2_gene_name=ybhS	side_2_gene_position=coding (911/1134 nt)	side_2_gene_product=predicted transporter subunit: membrane component of ABC superfamily	side_2_gene_strand=<	side_2_locus_tag=ECB_00760	side_2_overlap=0	side_2_possible_overlap_registers=32	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=26	side_2_redundant=0	side_2_weighted_read_count=26.00	total_non_overlap_reads=10
JC	167	.	REL606	1009100	-1	REL606	3511243	-1	0	alignment_overlap=4	coverage_minus=27	coverage_plus=16	flanking_left=36	flanking_right=36	frequency=6.819e-01	frequency_lower=5.666e-01	frequency_upper=7.825e-01	junction_effective_depth=57.50	junction_mixture_iterations=1	junction_possible_overlap_registers=25	junction_possible_overlap_registers_before_trimming=30	key=REL606__1009100__-1__REL606__3511247__-1__4____36__36__0__0	max_left=13	max_left_minus=9	max_left_plus=13	max_min_left=13	max_min_left_minus=9	max_min_left_plus=13	max_min_right=0	max_min_right_minus=0	max_min_right_plus=0	max_pos_hash_score=60	max_right=28	max_right_minus=28	max_right_plus=23	neg_log10_pos_hash_p_value=0.5	new_junction_coverage=0.68	new_junction_read_count=36	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=36.00	pos_hash_score=7	prediction=polymorphism	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.64	side_1_gene_name=pepN	side_1_gene_position=coding (1388/2613 nt)	side_1_gene_product=aminopeptidase N	side_1_gene_strand=>	side_1_locus_tag=ECB_00936	side_1_overlap=4	side_1_possible_overlap_registers=32	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=43	side_1_redundant=0	side_1_weighted_read_count=43.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=yhhX	side_2_gene_position=coding (1016/1038 nt)	side_2_gene_product=predicted oxidoreductase with NAD(P)-binding Rossmann-fold domain	side_2_gene_strand=<	side_2_locus_tag=ECB_03291	side_2_overlap=0	side_2_possible_overlap_registers=24	side_2_possible_overlap_registers_before_trimming=30	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=43
JC	168	.	REL606	1193615	1	REL606	4561283	1	0	alignment_overlap=0	coverage_minus=25	coverage_plus=25	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.407e-01	frequency_upper=1.000e+00	junction_effective_depth=49.00	junction_mixture_iterations=1	junction_possible_overlap_registers=28	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=12	junction_tied_reads_resolved=0	junction_tied_registers=4	key=REL606__4550679__1__REL606__4561283__1__0____36__36__1__0	low_quality_side_expected_read_count=0.7	low_quality_side_read_count=2	max_left=30	max_left_minus=14	max_left_plus=30	max_min_left=14	max_min_left_minus=14	max_min_left_plus=0	max_min_right=18	max_min_right_minus=6	max_min_right_plus=18	max_pos_hash_score=60	max_right=30	max_right_minus=30	max_right_plus=18	neg_log10_pos_hash_p_value=0.4	new_junction_coverage=0.83	new_junction_read_count=49	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=49.00	pos_hash_score=8	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS1	side_1_gene_position=noncoding (1/768 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=hsdR	side_2_gene_position=coding (3454/3513 nt)	side_2_gene_product=endonuclease R	side_2_gene_strand=<	side_2_locus_tag=ECB_04216	side_2_overlap=0	side_2_possible_overlap_registers=32	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=50
JC	169	.	REL606	1194382	-1	REL606	1428800	-1	0	alignment_overlap=0	coverage_minus=23	coverage_plus=84	flanking_left=36	flanking_right=36	frequency=9.366e-01	frequency_lower=8.853e-01	frequency_upper=9.694e-01	junction_effective_depth=114.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__1323488__-1__REL606__1428800__-1__0____36__36__1__0	max_left=25	max_left_minus=25	max_left_plus=22	max_min_left=13	max_min_left_minus=13	max_min_left_plus=12	max_min_right=15	max_min_right_minus=11	max_min_right_plus=15	max_pos_hash_score=66	max_right=31	max_right_minus=31	max_right_plus=29	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.69	new_junction_read_count=107	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=107.00	pos_hash_score=14	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS1	side_1_gene_position=noncoding (768/768 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.11	side_2_gene_name=ompN/ydbK	side_2_gene_position=intergenic (-301/+66)	side_2_gene_product=outer membrane pore protein N, non-specific/fused predicted pyruvate-flavodoxin oxidoreductase: conserved protein/conserved protein/FeS binding protein	side_2_gene_strand=</<	side_2_locus_tag=ECB_01348/ECB_01349	side_2_overlap=0	side_2_possible_overlap_registers=29	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=7	side_2_redundant=0	side_2_weighted_read_count=7.00	total_non_overlap_reads=107
JC	170	.	REL606	1420712	-1	REL606	1111786	-1	0	alignment_overlap=1	coverage_minus=63	coverage_plus=29	flanking_left=36	flanking_right=36	frequency=9.473e-01	frequency_lower=8.912e-01	frequency_upper=9.794e-01	junction_effective_depth=92.00	junction_mixture_iterations=1	junction_possible_overlap_registers=31	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=1	junction_tied_reads_resolved=2	junction_tied_registers=1	key=REL606__1420712__-1__REL606__1607917__1__1____36__36__0__1	low_quality_side_expected_read_count=1.5	low_quality_side_read_count=1	max_left=33	max_left_minus=28	max_left_plus=33	max_min_left=14	max_min_left_minus=14	max_min_left_plus=11	max_min_right=16	max_min_right_minus=8	max_min_right_plus=16	max_pos_hash_score=66	max_right=32	max_right_minus=28	max_right_plus=32	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.33	new_junction_read_count=87	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=87.00	pos_hash_score=14	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.07	side_1_gene_name=ynaK/ECB_01341	side_1_gene_position=intergenic (+24/-9)	side_1_gene_product=conserved protein/hypothetical protein	side_1_gene_strand=>/>	side_1_locus_tag=ECB_01340/ECB_01341	side_1_overlap=1	side_1_possible_overlap_registers=32	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=5	side_1_redundant=0	side_1_weighted_read_count=5.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=insE-1/serX	side_2_gene_position=intergenic (-55/+347)	side_2_gene_product=putative transposase-related protein/tRNA-Ser	side_2_gene_strand=</<	side_2_locus_tag=ECB_01029/ECB_t00024	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=92
JC	171	.	REL606	1480958	1	REL606	3923283	1	0	alignment_overlap=5	coverage_minus=3	coverage_plus=0	flanking_left=36	flanking_right=36	frequency=4.812e-02	frequency_lower=1.493e-02	frequency_upper=1.128e-01	junction_effective_depth=72.00	junction_mixture_iterations=2	junction_possible_overlap_registers=25	junction_possible_overlap_registers_before_trimming=29	key=REL606__1480958__1__REL606__3923278__1__5____36__36__0__0	max_left=23	max_left_minus=23	max_left_plus=0	max_min_left=0	max_min_left_minus=0	max_min_left_plus=0	max_min_right=8	max_min_right_minus=8	max_min_right_plus=0	max_pos_hash_score=58	max_right=8	max_right_minus=8	max_right_plus=0	neg_log10_pos_hash_p_value=1.2	new_junction_coverage=0.06	new_junction_read_count=3	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=3.00	pos_hash_score=3	prediction=polymorphism	reject=FREQUENCY_CUTOFF	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=1.31	side_1_gene_name=ydcR	side_1_gene_position=coding (846/1407 nt)	side_1_gene_product=fused predicted DNA-binding transcriptional regulator/predicted amino transferase	side_1_gene_strand=>	side_1_locus_tag=ECB_01396	side_1_overlap=5	side_1_possible_overlap_registers=32	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=88	side_1_redundant=0	side_1_weighted_read_count=88.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.95	side_2_gene_name=rep	side_2_gene_position=coding (805/2022 nt)	side_2_gene_product=DNA helicase and single-stranded DNA-dependent ATPase	side_2_gene_strand=>	side_2_locus_tag=ECB_03656	side_2_overlap=0	side_2_possible_overlap_registers=25	side_2_possible_overlap_registers_before_trimming=29	side_2_read_count=50	side_2_redundant=0	side_2_weighted_read_count=50.00	total_non_overlap_reads=3
JC	172	.	REL606	1729054	-1	REL606	666130	-1	0	alignment_overlap=0	coverage_minus=27	coverage_plus=35	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.450e-01	frequency_upper=1.000e+00	junction_effective_depth=53.00	junction_mixture_iterations=13	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__1729054__-1__REL606__2774435__1__0____36__36__0__1	max_left=31	max_left_minus=30	max_left_plus=31	max_min_left=15	max_min_left_minus=15	max_min_left_plus=10	max_min_right=17	max_min_right_minus=11	max_min_right_plus=17	max_pos_hash_score=66	max_right=31	max_right_minus=21	max_right_plus=31	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=0.84	new_junction_read_count=53	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=53.00	pos_hash_score=14	prediction=consensus	read_count_offset=4	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.54	side_1_gene_name=ydhV	side_1_gene_position=coding (2044/2103 nt)	side_1_gene_product=predicted oxidoreductase	side_1_gene_strand=<	side_1_locus_tag=ECB_01642	side_1_overlap=0	side_1_possible_overlap_registers=28	side_1_possible_overlap_registers_before_trimming=30	side_1_read_count=32	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=62
JC	173	.	REL606	1776437	-1	REL606	666130	-1	0	alignment_overlap=0	coverage_minus=62	coverage_plus=88	flanking_left=36	flanking_right=36	frequency=8.687e-01	frequency_lower=8.053e-01	frequency_upper=9.171e-01	junction_effective_depth=115.00	junction_mixture_iterations=1	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=1	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__1776437__-1__REL606__2774435__1__0____36__36__0__1	low_quality_side_expected_read_count=1.9	low_quality_side_read_count=1	max_left=35	max_left_minus=35	max_left_plus=31	max_min_left=11	max_min_left_minus=6	max_min_left_plus=11	max_min_right=17	max_min_right_minus=15	max_min_right_plus=17	max_pos_hash_score=66	max_right=32	max_right_minus=32	max_right_plus=32	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.62	new_junction_read_count=99	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=99.00	pos_hash_score=17	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.24	side_1_gene_name=pheS/pheM	side_1_gene_position=intergenic (-228/+56)	side_1_gene_product=phenylalanyl-tRNA synthetase alpha subunit/phenylalanyl-tRNA synthetase operon leader peptide	side_1_gene_strand=</<	side_1_locus_tag=ECB_01683/ECB_01684	side_1_overlap=0	side_1_possible_overlap_registers=31	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=16	side_1_redundant=0	side_1_weighted_read_count=16.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=150
JC	174	.	REL606	2157883	-1	REL606	666130	-1	0	alignment_overlap=0	coverage_minus=16	coverage_plus=67	flanking_left=36	flanking_right=36	frequency=9.869e-01	frequency_lower=9.429e-01	frequency_upper=9.992e-01	junction_effective_depth=84.00	junction_mixture_iterations=1	junction_possible_overlap_registers=32	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__2157883__-1__REL606__2774435__1__0____36__36__0__1	max_left=31	max_left_minus=31	max_left_plus=21	max_min_left=17	max_min_left_minus=17	max_min_left_plus=12	max_min_right=18	max_min_right_minus=3	max_min_right_plus=18	max_pos_hash_score=66	max_right=33	max_right_minus=23	max_right_plus=33	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.23	new_junction_read_count=83	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=83.00	pos_hash_score=16	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.02	side_1_gene_name=yehM	side_1_gene_position=coding (993/2280 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=>	side_1_locus_tag=ECB_02049	side_1_overlap=0	side_1_possible_overlap_registers=29	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=1	side_1_redundant=0	side_1_weighted_read_count=1.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=83
JC	175	.	REL606	2170662	1	REL606	664688	1	0	alignment_overlap=0	coverage_minus=16	coverage_plus=38	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.430e-01	frequency_upper=1.000e+00	junction_effective_depth=51.00	junction_mixture_iterations=1	junction_possible_overlap_registers=32	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=55	junction_tied_reads_resolved=3	junction_tied_registers=1	key=REL606__2170662__1__REL606__2775877__-1__0____36__36__0__1	max_left=34	max_left_minus=16	max_left_plus=34	max_min_left=16	max_min_left_minus=16	max_min_left_plus=12	max_min_right=12	max_min_right_minus=0	max_min_right_plus=12	max_pos_hash_score=66	max_right=35	max_right_minus=35	max_right_plus=32	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=0.76	new_junction_read_count=51	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=51.00	pos_hash_score=13	prediction=consensus	read_count_offset=3	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=yehZ	side_1_gene_position=coding (17/918 nt)	side_1_gene_product=predicted transporter subunit: periplasmic-binding component of ABC superfamily	side_1_gene_strand=<	side_1_locus_tag=ECB_02061	side_1_overlap=0	side_1_possible_overlap_registers=26	side_1_possible_overlap_registers_before_trimming=31	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=54
JC	176	.	REL606	2170664	-1	REL606	666130	-1	0	alignment_overlap=1	coverage_minus=44	coverage_plus=66	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.729e-01	frequency_upper=1.000e+00	junction_effective_depth=109.00	junction_mixture_iterations=1	junction_possible_overlap_registers=31	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__2170665__-1__REL606__2774435__1__1____36__36__0__1	max_left=32	max_left_minus=30	max_left_plus=32	max_min_left=17	max_min_left_minus=17	max_min_left_plus=12	max_min_right=16	max_min_right_minus=11	max_min_right_plus=16	max_pos_hash_score=64	max_right=31	max_right_minus=24	max_right_plus=31	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.67	new_junction_read_count=109	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=109.00	pos_hash_score=16	prediction=consensus	read_count_offset=3	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=yehZ	side_1_gene_position=coding (15/918 nt)	side_1_gene_product=predicted transporter subunit: periplasmic-binding component of ABC superfamily	side_1_gene_strand=<	side_1_locus_tag=ECB_02061	side_1_overlap=0	side_1_possible_overlap_registers=26	side_1_possible_overlap_registers_before_trimming=30	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=1	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=110
JC	177	.	REL606	2482732	1	REL606	2485952	-1	0	alignment_overlap=0	coverage_minus=12	coverage_plus=0	flanking_left=36	flanking_right=36	frequency=2.361e-01	frequency_lower=1.415e-01	frequency_upper=3.554e-01	junction_effective_depth=50.00	junction_mixture_iterations=1	junction_possible_overlap_registers=31	junction_possible_overlap_registers_before_trimming=34	key=REL606__2482732__1__REL606__2485952__-1__0____36__36__0__0	max_left=19	max_left_minus=19	max_left_plus=0	max_min_left=0	max_min_left_minus=0	max_min_left_plus=0	max_min_right=18	max_min_right_minus=18	max_min_right_plus=0	max_pos_hash_score=68	max_right=18	max_right_minus=18	max_right_plus=0	neg_log10_pos_hash_p_value=1.4	new_junction_coverage=0.18	new_junction_read_count=12	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=12.00	pos_hash_score=3	prediction=polymorphism	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.39	side_1_gene_name=yfeG/yffI	side_1_gene_position=intergenic (-31/+15)	side_1_gene_product=predicted DNA-binding transcriptional regulator/predicted carboxysome structural protein with predicted role in ethanolamine utilization	side_1_gene_strand=</<	side_1_locus_tag=ECB_02337/ECB_02338	side_1_overlap=0	side_1_possible_overlap_registers=29	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=24	side_1_redundant=0	side_1_weighted_read_count=24.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.80	side_2_gene_name=eutB	side_2_gene_position=coding (247/1362 nt)	side_2_gene_product=ethanolamine ammonia-lyase, large subunit, heavy chain	side_2_gene_strand=<	side_2_locus_tag=ECB_02341	side_2_overlap=0	side_2_possible_overlap_registers=31	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=52	side_2_redundant=0	side_2_weighted_read_count=52.00	total_non_overlap_reads=12
JC	178	.	REL606	2655783	-1	REL606	666130	-1	0	alignment_overlap=1	coverage_minus=51	coverage_plus=70	flanking_left=36	flanking_right=36	frequency=8.378e-01	frequency_lower=7.651e-01	frequency_upper=8.950e-01	junction_effective_depth=100.86	junction_mixture_iterations=4	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=40	junction_tied_reads_resolved=31	junction_tied_registers=2	key=REL606__2655784__-1__REL606__3894996__-1__1____36__36__0__1	max_left=33	max_left_minus=33	max_left_plus=29	max_min_left=11	max_min_left_minus=10	max_min_left_plus=11	max_min_right=16	max_min_right_minus=2	max_min_right_plus=16	max_pos_hash_score=64	max_right=34	max_right_minus=34	max_right_plus=31	neg_log10_pos_hash_p_value=0.0	new_junction_coverage=1.41	new_junction_read_count=86	new_junction_reference_weighted_read_count=0.93	new_junction_weighted_read_count=85.07	pos_hash_score=18	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.25	side_1_gene_name=yfiH	side_1_gene_position=coding (660/732 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=<	side_1_locus_tag=ECB_02483	side_1_overlap=0	side_1_possible_overlap_registers=28	side_1_possible_overlap_registers_before_trimming=33	side_1_read_count=15	side_1_redundant=0	side_1_weighted_read_count=15.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=1	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=121
JC	179	.	REL606	2714060	1	REL606	2717533	-1	0	alignment_overlap=0	coverage_minus=9	coverage_plus=0	flanking_left=36	flanking_right=36	frequency=1.158e-01	frequency_lower=6.245e-02	frequency_upper=1.920e-01	junction_effective_depth=80.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=34	key=REL606__2714060__1__REL606__2717533__-1__0____36__36__0__0	max_left=20	max_left_minus=20	max_left_plus=0	max_min_left=0	max_min_left_minus=0	max_min_left_plus=0	max_min_right=16	max_min_right_minus=16	max_min_right_plus=0	max_pos_hash_score=68	max_right=16	max_right_minus=16	max_right_plus=0	neg_log10_pos_hash_p_value=1.4	new_junction_coverage=0.14	new_junction_read_count=9	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=9.00	pos_hash_score=3	prediction=polymorphism	reject=FREQUENCY_CUTOFF	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=1.41	side_1_gene_name=csrA/alaS	side_1_gene_position=intergenic (-55/+180)	side_1_gene_product=carbon storage regulator/alanyl-tRNA synthetase	side_1_gene_strand=</<	side_1_locus_tag=ECB_02546/ECB_02547	side_1_overlap=0	side_1_possible_overlap_registers=31	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=92	side_1_redundant=0	side_1_weighted_read_count=92.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.77	side_2_gene_name=recX/recA	side_2_gene_position=intergenic (-35/+34)	side_2_gene_product=RecA regulator RecX/recombinase A	side_2_gene_strand=</<	side_2_locus_tag=ECB_02548/ECB_02549	side_2_overlap=0	side_2_possible_overlap_registers=31	side_2_possible_overlap_registers_before_trimming=34	side_2_read_count=50	side_2_redundant=0	side_2_weighted_read_count=50.00	total_non_overlap_reads=9
JC	180	.	REL606	2775877	-1	REL606	3035123	1	0	alignment_overlap=2	coverage_minus=52	coverage_plus=14	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.407e-01	frequency_upper=1.000e+00	junction_effective_depth=49.00	junction_mixture_iterations=1	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=32	junction_tied_reads_ambiguous=29	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__2775877__-1__REL606__3035121__1__2____36__36__0__0	low_quality_side_expected_read_count=1.0	low_quality_side_read_count=1	max_left=31	max_left_minus=31	max_left_plus=18	max_min_left=13	max_min_left_minus=10	max_min_left_plus=13	max_min_right=14	max_min_right_minus=13	max_min_right_plus=14	max_pos_hash_score=62	max_right=31	max_right_minus=31	max_right_plus=22	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=0.80	new_junction_read_count=49	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=49.00	pos_hash_score=13	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=<	side_1_overlap=2	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=0	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=ECB_02836	side_2_gene_position=coding (319/1224 nt)	side_2_gene_product=hypothetical type II secretion protein GspF	side_2_gene_strand=<	side_2_locus_tag=ECB_02836	side_2_overlap=0	side_2_possible_overlap_registers=26	side_2_possible_overlap_registers_before_trimming=32	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=66
JC	181	.	REL606	3015773	-1	REL606	666130	-1	0	alignment_overlap=1	coverage_minus=28	coverage_plus=50	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.536e-01	frequency_upper=1.000e+00	junction_effective_depth=63.00	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=50	junction_tied_reads_resolved=16	junction_tied_registers=2	key=REL606__3015774__-1__REL606__3894996__-1__1____36__36__0__1	max_left=29	max_left_minus=29	max_left_plus=22	max_min_left=16	max_min_left_minus=16	max_min_left_plus=10	max_min_right=15	max_min_right_minus=9	max_min_right_plus=15	max_pos_hash_score=62	max_right=34	max_right_minus=34	max_right_plus=29	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.00	new_junction_read_count=63	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=63.00	pos_hash_score=13	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=ECB_02816	side_1_gene_position=coding (1194/1677 nt)	side_1_gene_product=KpsD protein	side_1_gene_strand=>	side_1_locus_tag=ECB_02816	side_1_overlap=0	side_1_possible_overlap_registers=30	side_1_possible_overlap_registers_before_trimming=33	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=1	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=78
JC	182	.	REL606	3260571	1	REL606	3260564	-1	0	alignment_overlap=7	coverage_minus=26	coverage_plus=32	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.079e-01	frequency_upper=1.000e+00	junction_effective_depth=31.00	junction_mixture_iterations=1	junction_possible_overlap_registers=18	junction_possible_overlap_registers_before_trimming=27	key=REL606__3260571__1__REL606__3260571__-1__7____36__36__0__0	max_left=18	max_left_minus=18	max_left_plus=13	max_min_left=13	max_min_left_minus=0	max_min_left_plus=13	max_min_right=12	max_min_right_minus=12	max_min_right_plus=0	max_pos_hash_score=54	max_right=21	max_right_minus=12	max_right_plus=21	neg_log10_pos_hash_p_value=0.3	new_junction_coverage=0.82	new_junction_read_count=31	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=31.00	pos_hash_score=8	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=hflB	side_1_gene_position=coding (1599/1935 nt)	side_1_gene_product=protease, ATP-dependent zinc-metallo	side_1_gene_strand=<	side_1_locus_tag=ECB_03043	side_1_overlap=7	side_1_possible_overlap_registers=21	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=hflB	side_2_gene_position=coding (1606/1935 nt)	side_2_gene_product=protease, ATP-dependent zinc-metallo	side_2_gene_strand=<	side_2_locus_tag=ECB_03043	side_2_overlap=0	side_2_possible_overlap_registers=20	side_2_possible_overlap_registers_before_trimming=27	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=58
JC	183	.	REL606	3268052	1	REL606	666130	-1	0	alignment_overlap=0	coverage_minus=18	coverage_plus=23	flanking_left=36	flanking_right=36	frequency=5.221e-01	frequency_lower=4.120e-01	frequency_upper=6.306e-01	junction_effective_depth=63.42	junction_mixture_iterations=8	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__3268052__1__REL606__3652533__-1__0____36__36__0__1	low_quality_side_expected_read_count=0.6	low_quality_side_read_count=1	max_left=34	max_left_minus=34	max_left_plus=31	max_min_left=11	max_min_left_minus=9	max_min_left_plus=11	max_min_right=17	max_min_right_minus=16	max_min_right_plus=17	max_pos_hash_score=66	max_right=31	max_right_minus=27	max_right_plus=31	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=0.51	new_junction_read_count=31	new_junction_reference_weighted_read_count=2.73	new_junction_weighted_read_count=28.27	pos_hash_score=14	prediction=polymorphism	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.56	side_1_gene_name=yhbE/rpmA	side_1_gene_position=intergenic (-83/+44)	side_1_gene_product=conserved inner membrane protein/50S ribosomal protein L27	side_1_gene_strand=</<	side_1_locus_tag=ECB_03049/ECB_03050	side_1_overlap=0	side_1_possible_overlap_registers=32	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=38	side_1_redundant=0	side_1_weighted_read_count=31.49	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=41
JC	184	.	REL606	3360705	1	REL606	3363520	-1	0	alignment_overlap=2	coverage_minus=6	coverage_plus=0	flanking_left=36	flanking_right=36	frequency=5.924e-02	frequency_lower=2.653e-02	frequency_upper=1.125e-01	junction_effective_depth=104.50	junction_mixture_iterations=1	junction_possible_overlap_registers=30	junction_possible_overlap_registers_before_trimming=32	key=REL606__3360705__1__REL606__3363522__-1__2____36__36__0__0	max_left=20	max_left_minus=20	max_left_plus=0	max_min_left=0	max_min_left_minus=0	max_min_left_plus=0	max_min_right=14	max_min_right_minus=14	max_min_right_plus=0	max_pos_hash_score=64	max_right=14	max_right_minus=14	max_right_plus=0	neg_log10_pos_hash_p_value=1.3	new_junction_coverage=0.09	new_junction_read_count=6	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=6.00	pos_hash_score=3	prediction=polymorphism	reject=FREQUENCY_CUTOFF	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=1.53	side_1_gene_name=smf	side_1_gene_position=coding (761/1125 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=<	side_1_locus_tag=ECB_03136	side_1_overlap=2	side_1_possible_overlap_registers=32	side_1_possible_overlap_registers_before_trimming=34	side_1_read_count=103	side_1_redundant=0	side_1_weighted_read_count=103.00	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=1.49	side_2_gene_name=rrmB	side_2_gene_position=coding (409/1290 nt)	side_2_gene_product=16S rRNA m5C967 methyltransferase, S-adenosyl-L-methionine-dependent	side_2_gene_strand=>	side_2_locus_tag=ECB_03139	side_2_overlap=0	side_2_possible_overlap_registers=30	side_2_possible_overlap_registers_before_trimming=32	side_2_read_count=94	side_2_redundant=0	side_2_weighted_read_count=94.00	total_non_overlap_reads=6
JC	185	.	REL606	3511245	1	REL606	666130	-1	0	alignment_overlap=1	coverage_minus=11	coverage_plus=39	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.418e-01	frequency_upper=1.000e+00	junction_effective_depth=50.00	junction_mixture_iterations=1	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=33	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=1	key=REL606__3511244__1__REL606__3652533__-1__1____36__36__0__1	max_left=29	max_left_minus=29	max_left_plus=22	max_min_left=11	max_min_left_minus=4	max_min_left_plus=11	max_min_right=17	max_min_right_minus=17	max_min_right_plus=16	max_pos_hash_score=64	max_right=29	max_right_minus=29	max_right_plus=29	neg_log10_pos_hash_p_value=0.2	new_junction_coverage=0.82	new_junction_read_count=50	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=50.00	pos_hash_score=13	prediction=consensus	side_1_annotate_key=gene	side_1_continuation=0	side_1_coverage=0.00	side_1_gene_name=yhhX	side_1_gene_position=coding (1014/1038 nt)	side_1_gene_product=predicted oxidoreductase with NAD(P)-binding Rossmann-fold domain	side_1_gene_strand=<	side_1_locus_tag=ECB_03291	side_1_overlap=0	side_1_possible_overlap_registers=26	side_1_possible_overlap_registers_before_trimming=33	side_1_read_count=0	side_1_redundant=0	side_1_weighted_read_count=0.00	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=1	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=50
JC	186	.	REL606	3630716	-1	REL606	666130	-1	0	alignment_overlap=0	coverage_minus=23	coverage_plus=54	flanking_left=36	flanking_right=36	frequency=NA	frequency_lower=NA	frequency_upper=NA	junction_effective_depth=74.00	junction_possible_overlap_registers=29	junction_possible_overlap_registers_before_trimming=34	junction_tied_reads_ambiguous=0	junction_tied_reads_resolved=0	junction_tied_registers=2	key=REL606__3630716__-1__REL606__3652533__-1__0____36__36__1__1	low_quality_side_expected_read_count=1.0	low_quality_side_read_count=1	max_left=32	max_left_minus=15	max_left_plus=32	max_min_left=15	max_min_left_minus=15	max_min_left_plus=14	max_min_right=17	max_min_right_minus=0	max_min_right_plus=17	max_pos_hash_score=64	max_right=31	max_right_minus=28	max_right_plus=31	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.21	new_junction_read_count=74	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=74.00	pos_hash_score=17	prediction=unknown	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=ldrD/yhjV	side_1_gene_position=intergenic (-171/-305)	side_1_gene_product=toxic polypeptide, small/predicted transporter	side_1_gene_strand=</>	side_1_locus_tag=ECB_03389/ECB_03390	side_1_overlap=0	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=1	side_1_weighted_read_count=NA	side_2_annotate_key=repeat	side_2_continuation=0	side_2_coverage=NA	side_2_gene_name=IS150	side_2_gene_position=noncoding (1443/1443 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_overlap=0	side_2_possible_overlap_registers=NA	side_2_possible_overlap_registers_before_trimming=NA	side_2_read_count=NA	side_2_redundant=1	side_2_weighted_read_count=NA	total_non_overlap_reads=77
JC	187	.	REL606	3894996	-1	REL606	3901457	1	0	alignment_overlap=4	coverage_minus=35	coverage_plus=62	flanking_left=36	flanking_right=36	frequency=1.000e+00	frequency_lower=9.641e-01	frequency_upper=1.000e+00	junction_effective_depth=82.00	junction_mixture_iterations=1	junction_possible_overlap_registers=27	junction_possible_overlap_registers_before_trimming=30	key=REL606__3894999__-1__REL606__3901456__1__4____36__36__0__0	max_left=31	max_left_minus=31	max_left_plus=24	max_min_left=15	max_min_left_minus=15	max_min_left_plus=10	max_min_right=15	max_min_right_minus=15	max_min_right_plus=8	max_pos_hash_score=60	max_right=30	max_right_minus=28	max_right_plus=30	neg_log10_pos_hash_p_value=0.1	new_junction_coverage=1.44	new_junction_read_count=82	new_junction_reference_weighted_read_count=0.00	new_junction_weighted_read_count=82.00	pos_hash_score=15	prediction=consensus	side_1_annotate_key=repeat	side_1_continuation=0	side_1_coverage=NA	side_1_gene_name=IS150	side_1_gene_position=noncoding (1443/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_overlap=1	side_1_possible_overlap_registers=NA	side_1_possible_overlap_registers_before_trimming=NA	side_1_read_count=NA	side_1_redundant=0	side_1_weighted_read_count=NA	side_2_annotate_key=gene	side_2_continuation=0	side_2_coverage=0.00	side_2_gene_name=yieO	side_2_gene_position=coding (963/1428 nt)	side_2_gene_product=predicted multidrug or homocysteine efflux system	side_2_gene_strand=<	side_2_locus_tag=ECB_03640	side_2_overlap=3	side_2_possible_overlap_registers=31	side_2_possible_overlap_registers_before_trimming=33	side_2_read_count=0	side_2_redundant=0	side_2_weighted_read_count=0.00	total_non_overlap_reads=97
CN	188	.	REL606	547701	550400	0	gene_name=[nmpC]–ybcU	gene_product=[nmpC],ybcR,ybcS,ybcT,ybcU	locus_tag=[ECB_00503]–[ECB_00509]	redundant_before=800	relative_coverage=0	tile_size=100
CN	189	.	REL606	1609201	1615400	0	gene_name=ybcW–ECB_01523	gene_product=ybcW,gnsB,ynfN,ECB_01516,cspI,ydfP,ydfQ,ydfR,essQ,ECB_01522,ECB_01523	locus_tag=[ECB_01513]–[ECB_01523]	redundant_after=1400	redundant_before=2700	relative_coverage=0	tile_size=100
CN	190	.	REL606	2032701	2055500	0	gene_name=[manB]–[cpsG]	gene_product=[manB],manC,insB-14,insA-14,wbbD,wbbC,wzy,wbbB,wbbA,vioB,vioA,wzx,rmlC,rfbA,rfbD,rfbB,galF,wcaM,wcaL,wcaK,wzxC,wcaJ,[cpsG]	locus_tag=[ECB_01932]–[ECB_01954]	redundant_after=500	redundant_before=500	relative_coverage=0	tile_size=100
CN	191	.	REL606	2087001	2122400	0	gene_name=yegM–ECB_02012	gene_product=yegM,yegN,yegO,yegB,baeS,baeR,yegP,yegQ,ogrK,yegZ,ECB_01989,ECB_01990,ECB_01991,ECB_01992,ECB_01993,ECB_01994,ECB_01995,ECB_01996,ECB_01997,ECB_01998,ECB_01999,ECB_02000,ECB_02001,ECB_02002,ECB_02003,ECB_02004,ECB_02005,ECB_02006,ECB_02007,ECB_02008,ECB_02009,ECB_02010,ECB_02011,ECB_02012	locus_tag=[ECB_01979]–[ECB_02012]	redundant_before=1100	relative_coverage=0	tile_size=100
CN	192	.	REL606	3015801	3035100	0	gene_name=[ECB_02816]–[ECB_02836]	gene_product=[ECB_02816],ECB_02817,ECB_02818,ECB_02819,ECB_02820,ECB_02821,ECB_02822,insB-22,insA-22,ECB_02825,ECB_02826,ECB_02827,ECB_02828,yghD,yghE,ECB_02831,ECB_02832,ECB_02833,ECB_02834,ECB_02835,[ECB_02836]	locus_tag=[ECB_02816]–[ECB_02836]	relative_coverage=0	tile_size=100
CN	193	.	REL606	3742001	3742200	0	gene_name=waaT	gene_position=pseudogene (166-365/405 nt)	gene_product=UDP-galactose:(Glucosyl) LPS alpha1,2-galactosyltransferase WaaT	gene_strand=<	locus_tag=ECB_03483	redundant_before=800	relative_coverage=0.0692	tile_size=100
CN	194	.	REL606	3895001	3901500	0	gene_name=rbsD–[yieO]	gene_product=rbsD,rbsA,rbsC,rbsB,rbsK,rbsR,[yieO]	locus_tag=[ECB_03634]–[ECB_03640]	redundant_before=1500	relative_coverage=0	tile_size=100
CN	195	.	REL606	4522401	4561300	0	gene_name=[fimB]–[hsdR]	gene_product=[fimB],fimE,fimA,fimI,fimC,fimD,fimF,fimG,fimH,gntP,uxuA,uxuB,uxuR,yjiC,yjiD,yjiE,iadA,yjiG,yjiH,kptA,yjiJ,yjiK,yjiL,yjiM,yjiN,yjiO,yjiPQ,insA-28,insB-28,yjiV,mcrC,mcrB,yjiW,hsdS,hsdM,[hsdR]	locus_tag=[ECB_04179]–[ECB_04216]	redundant_before=900	relative_coverage=0	tile_size=100
UN	196	.	REL606	274	283
UN	197	.	REL606	5245	5252
UN	198	.	REL606	8245	8249
UN	199	.	REL606	14499	14501
UN	200	.	REL606	15538	15551
UN	201	.	REL606	15812	15826
UN	202	.	REL606	15861	15861
UN	203	.	REL606	15864	15864
UN	204	.	REL606	15866	15867
UN	205	.	REL606	16133	16139
UN	206	.	REL606	16229	16230
UN	207	.	REL606	16263	16268
UN	208	.	REL606	16548	16548
UN	209	.	REL606	16550	16557
UN	210	.	REL606	16593	16594
UN	211	.	REL606	23417	23417
UN	212	.	REL606	29784	29784
UN	213	.	REL606	34908	34918
UN	214	.	REL606	37703	37709
UN	215	.	REL606	40346	40347
UN	216	.	REL606	44115	44116
UN	217	.	REL606	44376	44377
UN	218	.	REL606	44699	44701
UN	219	.	REL606	45852	45853
UN	220	.	REL606	50865	50865
UN	221	.	REL606	54532	54532
UN	222	.	REL606	54534	54534
UN	223	.	REL606	54539	54542
UN	224	.	REL606	54544	54544
UN	225	.	REL606	56880	56891
UN	226	.	REL606	56938	56941
UN	227	.	REL606	69398	69401
UN	228	.	REL606	69430	69458
UN	229	.	REL606	69524	69571
UN	230	.	REL606	73898	73903
UN	231	.	REL606	77250	77251
UN	232	.	REL606	81281	81282
UN	233	.	REL606	81779	81779
UN	234	.	REL606	81783	81786
UN	235	.	REL606	86391	86391
UN	236	.	REL606	86393	86393
UN	237	.	REL606	92009	92018
UN	238	.	REL606	95839	95839
UN	239	.	REL606	96327	96330
UN	240	.	REL606	103196	103196
UN	241	.	REL606	103220	103220
UN	242	.	REL606	103254	103259
UN	243	.	REL606	104602	104602
UN	244	.	REL606	104607	104607
UN	245	.	REL606	112020	112021
UN	246	.	REL606	122968	122968
UN	247	.	REL606	122975	122980
UN	248	.	REL606	124303	124310
UN	249	.	REL606	125225	125230
UN	250	.	REL606	130408	130415
UN	251	.	REL606	130417	130417
UN	252	.	REL606	133929	133934
UN	253	.	REL606	135433	135441
UN	254	.	REL606	146848	146848
UN	255	.	REL606	152490	152500
UN	256	.	REL606	152655	152655
UN	257	.	REL606	166497	166497
UN	258	.	REL606	167194	167198
UN	259	.	REL606	167425	167458
UN	260	.	REL606	168092	168093
UN	261	.	REL606	168152	168155
UN	262	.	REL606	169320	169320
UN	263	.	REL606	169326	169326
UN	264	.	REL606	173098	173098
UN	265	.	REL606	173100	173106
UN	266	.	REL606	174107	174107
UN	267	.	REL606	182597	182599
UN	268	.	REL606	182601	182602
UN	269	.	REL606	196311	196315
UN	270	.	REL606	207967	207968
UN	271	.	REL606	211769	211769
UN	272	.	REL606	213486	213487
UN	273	.	REL606	214458	214469
UN	274	.	REL606	215239	215239
UN	275	.	REL606	224013	224018
UN	276	.	REL606	226379	226393
UN	277	.	REL606	226814	226817
UN	278	.	REL606	226954	226975
UN	279	.	REL606	227159	227160
UN	280	.	REL606	227192	227222
UN	281	.	REL606	227295	227326
UN	282	.	REL606	227497	227497
UN	283	.	REL606	227499	227500
UN	284	.	REL606	227504	227513
UN	285	.	REL606	227889	227900
UN	286	.	REL606	227906	227907
UN	287	.	REL606	227911	227911
UN	288	.	REL606	227916	227916
UN	289	.	REL606	228268	228274
UN	290	.	REL606	228369	228371
UN	291	.	REL606	228835	228837
UN	292	.	REL606	228842	228854
UN	293	.	REL606	229015	229023
UN	294	.	REL606	229871	229875
UN	295	.	REL606	230298	230301
UN	296	.	REL606	230395	230401
UN	297	.	REL606	230465	230471
UN	298	.	REL606	230793	230798
UN	299	.	REL606	230928	230928
UN	300	.	REL606	231353	231369
UN	301	.	REL606	231521	231526
UN	302	.	REL606	231736	231755
UN	303	.	REL606	231889	231893
UN	304	.	REL606	234716	234716
UN	305	.	REL606	234718	234720
UN	306	.	REL606	236593	236594
UN	307	.	REL606	239875	239875
UN	308	.	REL606	241753	241760
UN	309	.	REL606	241815	241815
UN	310	.	REL606	242193	242193
UN	311	.	REL606	244280	244280
UN	312	.	REL606	244282	244283
UN	313	.	REL606	249163	249168
UN	314	.	REL606	250261	250262
UN	315	.	REL606	250713	250713
UN	316	.	REL606	251094	251102
UN	317	.	REL606	251528	251531
UN	318	.	REL606	256431	256433
UN	319	.	REL606	258217	258218
UN	320	.	REL606	263233	263236
UN	321	.	REL606	264746	264746
UN	322	.	REL606	265320	265332
UN	323	.	REL606	266572	266572
UN	324	.	REL606	267977	267988
UN	325	.	REL606	268711	268717
UN	326	.	REL606	272646	272646
UN	327	.	REL606	272702	272704
UN	328	.	REL606	274405	274405
UN	329	.	REL606	279887	279887
UN	330	.	REL606	279889	279889
UN	331	.	REL606	291667	291675
UN	332	.	REL606	297463	297463
UN	333	.	REL606	302156	302162
UN	334	.	REL606	304186	304190
UN	335	.	REL606	304912	304913
UN	336	.	REL606	312126	312126
UN	337	.	REL606	312433	312433
UN	338	.	REL606	312435	312552
UN	339	.	REL606	312661	312697
UN	340	.	REL606	321732	321740
UN	341	.	REL606	322400	322451
UN	342	.	REL606	322483	322547
UN	343	.	REL606	326325	326325
UN	344	.	REL606	326685	326687
UN	345	.	REL606	326888	326888
UN	346	.	REL606	327279	327284
UN	347	.	REL606	328245	328257
UN	348	.	REL606	330057	330107
UN	349	.	REL606	330257	330311
UN	350	.	REL606	332927	332931
UN	351	.	REL606	333443	333445
UN	352	.	REL606	333448	333448
UN	353	.	REL606	342262	342262
UN	354	.	REL606	343347	343347
UN	355	.	REL606	346904	346908
UN	356	.	REL606	347703	347704
UN	357	.	REL606	349756	349756
UN	358	.	REL606	350282	350284
UN	359	.	REL606	350286	350290
UN	360	.	REL606	351430	351437
UN	361	.	REL606	353612	353612
UN	362	.	REL606	370826	370827
UN	363	.	REL606	376992	377021
UN	364	.	REL606	379840	379840
UN	365	.	REL606	379843	379843
UN	366	.	REL606	379845	379845
UN	367	.	REL606	380996	380997
UN	368	.	REL606	391296	391299
UN	369	.	REL606	391306	391311
UN	370	.	REL606	391315	391315
UN	371	.	REL606	391444	391452
UN	372	.	REL606	393137	393139
UN	373	.	REL606	394584	394589
UN	374	.	REL606	401794	401794
UN	375	.	REL606	402541	402544
UN	376	.	REL606	402784	402791
UN	377	.	REL606	404216	404216
UN	378	.	REL606	404219	404220
UN	379	.	REL606	404222	404222
UN	380	.	REL606	405822	405822
UN	381	.	REL606	414252	414253
UN	382	.	REL606	417994	418001
UN	383	.	REL606	420053	420054
UN	384	.	REL606	422767	422767
UN	385	.	REL606	423091	423091
UN	386	.	REL606	434996	434996
UN	387	.	REL606	445376	445376
UN	388	.	REL606	450896	450900
UN	389	.	REL606	455109	455116
UN	390	.	REL606	461980	461986
UN	391	.	REL606	463017	463017
UN	392	.	REL606	463022	463023
UN	393	.	REL606	464735	464740
UN	394	.	REL606	464745	464745
UN	395	.	REL606	465127	465127
UN	396	.	REL606	465329	465350
UN	397	.	REL606	465384	465386
UN	398	.	REL606	467550	467551
UN	399	.	REL606	467553	467555
UN	400	.	REL606	469073	469073
UN	401	.	REL606	469594	469604
UN	402	.	REL606	469946	469951
UN	403	.	REL606	471613	471614
UN	404	.	REL606	471618	471618
UN	405	.	REL606	480763	480956
UN	406	.	REL606	484074	484075
UN	407	.	REL606	484077	484077
UN	408	.	REL606	489546	489547
UN	409	.	REL606	489549	489552
UN	410	.	REL606	489558	489558
UN	411	.	REL606	494704	494704
UN	412	.	REL606	495456	495481
UN	413	.	REL606	495586	495586
UN	414	.	REL606	495592	495602
UN	415	.	REL606	495616	495619
UN	416	.	REL606	495678	495689
UN	417	.	REL606	495771	495790
UN	418	.	REL606	495792	495792
UN	419	.	REL606	495866	495875
UN	420	.	REL606	495879	495893
UN	421	.	REL606	495902	495903
UN	422	.	REL606	495922	495923
UN	423	.	REL606	495981	495993
UN	424	.	REL606	496002	496002
UN	425	.	REL606	496012	496012
UN	426	.	REL606	496014	496014
UN	427	.	REL606	496017	496021
UN	428	.	REL606	496106	496129
UN	429	.	REL606	496204	496204
UN	430	.	REL606	496206	496214
UN	431	.	REL606	496407	496408
UN	432	.	REL606	496415	496415
UN	433	.	REL606	496433	496443
UN	434	.	REL606	496780	496787
UN	435	.	REL606	496939	496941
UN	436	.	REL606	496943	496943
UN	437	.	REL606	496946	496969
UN	438	.	REL606	497033	497038
UN	439	.	REL606	497041	497050
UN	440	.	REL606	497311	497312
UN	441	.	REL606	497319	497319
UN	442	.	REL606	497322	497322
UN	443	.	REL606	497410	497411
UN	444	.	REL606	497433	497433
UN	445	.	REL606	497467	497467
UN	446	.	REL606	498184	498206
UN	447	.	REL606	498486	498486
UN	448	.	REL606	498533	498533
UN	449	.	REL606	498536	498536
UN	450	.	REL606	498539	498539
UN	451	.	REL606	498580	498585
UN	452	.	REL606	498607	498614
UN	453	.	REL606	498617	498617
UN	454	.	REL606	498685	498685
UN	455	.	REL606	498720	498724
UN	456	.	REL606	498726	498727
UN	457	.	REL606	498729	498729
UN	458	.	REL606	498741	498742
UN	459	.	REL606	498801	498811
UN	460	.	REL606	498845	498851
UN	461	.	REL606	514477	514489
UN	462	.	REL606	517557	517557
UN	463	.	REL606	519982	519988
UN	464	.	REL606	523151	523159
UN	465	.	REL606	527209	527215
UN	466	.	REL606	527295	527295
UN	467	.	REL606	527300	527300
UN	468	.	REL606	528754	528754
UN	469	.	REL606	539437	539443
UN	470	.	REL606	543892	543895
UN	471	.	REL606	546186	546190
UN	472	.	REL606	547212	547214
UN	473	.	REL606	547216	547216
UN	474	.	REL606	547689	550352
UN	475	.	REL606	551247	551259
UN	476	.	REL606	555950	555950
UN	477	.	REL606	558072	558077
UN	478	.	REL606	571722	571732
UN	479	.	REL606	572617	572622
UN	480	.	REL606	572728	572736
UN	481	.	REL606	572797	572807
UN	482	.	REL606	578948	578949
UN	483	.	REL606	582060	582061
UN	484	.	REL606	589138	589138
UN	485	.	REL606	600636	600636
UN	486	.	REL606	601521	601524
UN	487	.	REL606	605455	605455
UN	488	.	REL606	607325	607338
UN	489	.	REL606	609402	609402
UN	490	.	REL606	613246	613246
UN	491	.	REL606	618556	618563
UN	492	.	REL606	619357	619360
UN	493	.	REL606	619378	619379
UN	494	.	REL606	619554	619555
UN	495	.	REL606	619656	619656
UN	496	.	REL606	619659	619663
UN	497	.	REL606	621280	621285
UN	498	.	REL606	625044	625044
UN	499	.	REL606	627113	627116
UN	500	.	REL606	627119	627122
UN	501	.	REL606	628722	628722
UN	502	.	REL606	629672	629675
UN	503	.	REL606	629975	629982
UN	504	.	REL606	631748	631755
UN	505	.	REL606	632820	632820
UN	506	.	REL606	633249	633251
UN	507	.	REL606	638294	638295
UN	508	.	REL606	648058	648069
UN	509	.	REL606	659719	659724
UN	510	.	REL606	659726	659735
UN	511	.	REL606	664531	664532
UN	512	.	REL606	665277	665283
UN	513	.	REL606	676516	676517
UN	514	.	REL606	678554	678575
UN	515	.	REL606	678662	678682
UN	516	.	REL606	678784	678810
UN	517	.	REL606	678880	678901
UN	518	.	REL606	678989	679011
UN	519	.	REL606	679181	679202
UN	520	.	REL606	686477	686482
UN	521	.	REL606	688215	688216
UN	522	.	REL606	694040	694040
UN	523	.	REL606	694044	694044
UN	524	.	REL606	702538	702538
UN	525	.	REL606	702540	702544
UN	526	.	REL606	704403	704405
UN	527	.	REL606	706547	706548
UN	528	.	REL606	706551	706551
UN	529	.	REL606	706555	706555
UN	530	.	REL606	708469	708469
UN	531	.	REL606	711246	711249
UN	532	.	REL606	711472	711480
UN	533	.	REL606	711862	711868
UN	534	.	REL606	711870	711870
UN	535	.	REL606	711876	711884
UN	536	.	REL606	712048	712048
UN	537	.	REL606	712052	712056
UN	538	.	REL606	712062	712072
UN	539	.	REL606	712089	712135
UN	540	.	REL606	712227	712290
UN	541	.	REL606	712300	712300
UN	542	.	REL606	712323	712362
UN	543	.	REL606	712397	712435
UN	544	.	REL606	712543	712543
UN	545	.	REL606	712584	712584
UN	546	.	REL606	712587	712622
UN	547	.	REL606	712634	712646
UN	548	.	REL606	712677	712685
UN	549	.	REL606	712736	712768
UN	550	.	REL606	712867	712948
UN	551	.	REL606	713921	714003
UN	552	.	REL606	714005	714005
UN	553	.	REL606	714064	714065
UN	554	.	REL606	714127	714141
UN	555	.	REL606	714144	714144
UN	556	.	REL606	714146	714146
UN	557	.	REL606	714217	714232
UN	558	.	REL606	714291	714299
UN	559	.	REL606	714332	714339
UN	560	.	REL606	714458	714556
UN	561	.	REL606	714603	714633
UN	562	.	REL606	714735	714757
UN	563	.	REL606	714784	714813
UN	564	.	REL606	715400	715407
UN	565	.	REL606	717916	717929
UN	566	.	REL606	718115	718122
UN	567	.	REL606	719178	719194
UN	568	.	REL606	719382	719394
UN	569	.	REL606	719685	719687
UN	570	.	REL606	722884	722889
UN	571	.	REL606	724423	724435
UN	572	.	REL606	726781	726781
UN	573	.	REL606	726783	726785
UN	574	.	REL606	737312	737315
UN	575	.	REL606	739238	739239
UN	576	.	REL606	739241	739243
UN	577	.	REL606	740382	740395
UN	578	.	REL606	742326	742326
UN	579	.	REL606	742328	742329
UN	580	.	REL606	755343	755345
UN	581	.	REL606	755875	755877
UN	582	.	REL606	756528	756535
UN	583	.	REL606	759155	759159
UN	584	.	REL606	761461	761466
UN	585	.	REL606	761468	761485
UN	586	.	REL606	761664	761695
UN	587	.	REL606	761697	761697
UN	588	.	REL606	761699	761699
UN	589	.	REL606	761745	761768
UN	590	.	REL606	761876	761906
UN	591	.	REL606	761956	761974
UN	592	.	REL606	762179	762200
UN	593	.	REL606	762381	762381
UN	594	.	REL606	762386	762410
UN	595	.	REL606	764665	764666
UN	596	.	REL606	765460	765460
UN	597	.	REL606	790432	790433
UN	598	.	REL606	804540	804540
UN	599	.	REL606	805182	805182
UN	600	.	REL606	813816	813816
UN	601	.	REL606	814922	814927
UN	602	.	REL606	818110	818111
UN	603	.	REL606	826107	826107
UN	604	.	REL606	827141	827143
UN	605	.	REL606	827146	827146
UN	606	.	REL606	827912	827919
UN	607	.	REL606	828332	828335
UN	608	.	REL606	830959	830962
UN	609	.	REL606	833662	833664
UN	610	.	REL606	833667	833667
UN	611	.	REL606	833670	833670
UN	612	.	REL606	835697	835697
UN	613	.	REL606	839812	839818
UN	614	.	REL606	840894	840899
UN	615	.	REL606	845320	845322
UN	616	.	REL606	850215	850227
UN	617	.	REL606	851064	851064
UN	618	.	REL606	851747	851748
UN	619	.	REL606	853228	853230
UN	620	.	REL606	854862	854866
UN	621	.	REL606	854868	854868
UN	622	.	REL606	856617	856622
UN	623	.	REL606	864769	864769
UN	624	.	REL606	865232	865235
UN	625	.	REL606	865841	865841
UN	626	.	REL606	872424	872429
UN	627	.	REL606	880730	880733
UN	628	.	REL606	884692	884692
UN	629	.	REL606	884697	884697
UN	630	.	REL606	888295	888301
UN	631	.	REL606	893671	893674
UN	632	.	REL606	893702	893718
UN	633	.	REL606	901850	901850
UN	634	.	REL606	907181	907190
UN	635	.	REL606	909155	909165
UN	636	.	REL606	913796	913796
UN	637	.	REL606	917511	917512
UN	638	.	REL606	918099	918099
UN	639	.	REL606	925178	925179
UN	640	.	REL606	925181	925181
UN	641	.	REL606	929335	929341
UN	642	.	REL606	931785	931785
UN	643	.	REL606	931793	931810
UN	644	.	REL606	931850	931850
UN	645	.	REL606	931854	931857
UN	646	.	REL606	931859	931872
UN	647	.	REL606	935371	935376
UN	648	.	REL606	937245	937246
UN	649	.	REL606	941094	941094
UN	650	.	REL606	941096	941096
UN	651	.	REL606	942574	942680
UN	652	.	REL606	942735	942861
UN	653	.	REL606	942912	942936
UN	654	.	REL606	944815	944815
UN	655	.	REL606	949314	949319
UN	656	.	REL606	950979	950980
UN	657	.	REL606	952703	952710
UN	658	.	REL606	954089	954094
UN	659	.	REL606	967410	967415
UN	660	.	REL606	988923	988923
UN	661	.	REL606	991952	991952
UN	662	.	REL606	995440	995441
UN	663	.	REL606	999325	999327
UN	664	.	REL606	1013414	1013416
UN	665	.	REL606	1015800	1015802
UN	666	.	REL606	1025263	1025274
UN	667	.	REL606	1025890	1025895
UN	668	.	REL606	1030388	1030395
UN	669	.	REL606	1047817	1047817
UN	670	.	REL606	1048282	1048283
UN	671	.	REL606	1048918	1048920
UN	672	.	REL606	1049930	1049930
UN	673	.	REL606	1049935	1049943
UN	674	.	REL606	1060756	1060760
UN	675	.	REL606	1062334	1062337
UN	676	.	REL606	1072034	1072050
UN	677	.	REL606	1074674	1074678
UN	678	.	REL606	1075702	1075704
UN	679	.	REL606	1084776	1084790
UN	680	.	REL606	1085146	1085146
UN	681	.	REL606	1090044	1090045
UN	682	.	REL606	1093283	1093286
UN	683	.	REL606	1096892	1096892
UN	684	.	REL606	1097205	1097207
UN	685	.	REL606	1102959	1102962
UN	686	.	REL606	1108373	1108375
UN	687	.	REL606	1111813	1111838
UN	688	.	REL606	1111910	1111917
UN	689	.	REL606	1111994	1112027
UN	690	.	REL606	1112106	1112106
UN	691	.	REL606	1112163	1112163
UN	692	.	REL606	1112167	1112168
UN	693	.	REL606	1114527	1114532
UN	694	.	REL606	1114536	1114536
UN	695	.	REL606	1119705	1119716
UN	696	.	REL606	1128101	1128105
UN	697	.	REL606	1129790	1129790
UN	698	.	REL606	1139813	1139827
UN	699	.	REL606	1142646	1142654
UN	700	.	REL606	1146779	1146779
UN	701	.	REL606	1149265	1149265
UN	702	.	REL606	1149269	1149271
UN	703	.	REL606	1151480	1151481
UN	704	.	REL606	1160267	1160269
UN	705	.	REL606	1161049	1161049
UN	706	.	REL606	1165634	1165639
UN	707	.	REL606	1167556	1167565
UN	708	.	REL606	1173342	1173342
UN	709	.	REL606	1176828	1176829
UN	710	.	REL606	1177316	1177340
UN	711	.	REL606	1177400	1177410
UN	712	.	REL606	1182402	1182405
UN	713	.	REL606	1184647	1184649
UN	714	.	REL606	1185424	1185433
UN	715	.	REL606	1188059	1188069
UN	716	.	REL606	1194111	1194115
UN	717	.	REL606	1204066	1204066
UN	718	.	REL606	1207598	1207598
UN	719	.	REL606	1219349	1219351
UN	720	.	REL606	1219353	1219363
UN	721	.	REL606	1220080	1220080
UN	722	.	REL606	1222785	1222792
UN	723	.	REL606	1228734	1228738
UN	724	.	REL606	1231607	1231608
UN	725	.	REL606	1240017	1240017
UN	726	.	REL606	1240020	1240020
UN	727	.	REL606	1247402	1247405
UN	728	.	REL606	1252329	1252329
UN	729	.	REL606	1254346	1254360
UN	730	.	REL606	1269253	1269351
UN	731	.	REL606	1269353	1269354
UN	732	.	REL606	1269357	1269357
UN	733	.	REL606	1269359	1269359
UN	734	.	REL606	1269361	1269361
UN	735	.	REL606	1269411	1269443
UN	736	.	REL606	1269550	1269581
UN	737	.	REL606	1269788	1269885
UN	738	.	REL606	1269941	1270000
UN	739	.	REL606	1270054	1270669
UN	740	.	REL606	1270724	1270743
UN	741	.	REL606	1270853	1270863
UN	742	.	REL606	1271956	1271965
UN	743	.	REL606	1279430	1279434
UN	744	.	REL606	1280233	1280238
UN	745	.	REL606	1287067	1287093
UN	746	.	REL606	1287361	1287388
UN	747	.	REL606	1300646	1300655
UN	748	.	REL606	1309413	1309417
UN	749	.	REL606	1309420	1309420
UN	750	.	REL606	1310739	1310744
UN	751	.	REL606	1315347	1315349
UN	752	.	REL606	1315432	1315435
UN	753	.	REL606	1316060	1316064
UN	754	.	REL606	1318184	1318193
UN	755	.	REL606	1320103	1320108
UN	756	.	REL606	1328140	1328140
UN	757	.	REL606	1333962	1333967
UN	758	.	REL606	1336302	1336305
UN	759	.	REL606	1340298	1340298
UN	760	.	REL606	1349559	1349572
UN	761	.	REL606	1350057	1350067
UN	762	.	REL606	1350520	1350520
UN	763	.	REL606	1353176	1353181
UN	764	.	REL606	1353184	1353184
UN	765	.	REL606	1371593	1371599
UN	766	.	REL606	1382417	1382418
UN	767	.	REL606	1382420	1382420
UN	768	.	REL606	1382423	1382424
UN	769	.	REL606	1383157	1383157
UN	770	.	REL606	1397533	1397540
UN	771	.	REL606	1402579	1402585
UN	772	.	REL606	1418071	1418076
UN	773	.	REL606	1419877	1419877
UN	774	.	REL606	1422043	1422051
UN	775	.	REL606	1422205	1422206
UN	776	.	REL606	1422213	1422214
UN	777	.	REL606	1422235	1422240
UN	778	.	REL606	1422425	1422427
UN	779	.	REL606	1425164	1425164
UN	780	.	REL606	1425991	1425993
UN	781	.	REL606	1434683	1434683
UN	782	.	REL606	1436152	1436159
UN	783	.	REL606	1454430	1454430
UN	784	.	REL606	1456486	1456487
UN	785	.	REL606	1460278	1460290
UN	786	.	REL606	1462254	1462319
UN	787	.	REL606	1490200	1490200
UN	788	.	REL606	1490211	1490218
UN	789	.	REL606	1490220	1490222
UN	790	.	REL606	1492597	1492601
UN	791	.	REL606	1498398	1498440
UN	792	.	REL606	1498855	1498862
UN	793	.	REL606	1500331	1500333
UN	794	.	REL606	1500336	1500336
UN	795	.	REL606	1500338	1500343
UN	796	.	REL606	1500442	1500451
UN	797	.	REL606	1500532	1500534
UN	798	.	REL606	1500586	1500587
UN	799	.	REL606	1500620	1500639
UN	800	.	REL606	1500699	1500747
UN	801	.	REL606	1500831	1500837
UN	802	.	REL606	1500841	1500841
UN	803	.	REL606	1500869	1500869
UN	804	.	REL606	1500872	1500873
UN	805	.	REL606	1500875	1500890
UN	806	.	REL606	1500977	1500996
UN	807	.	REL606	1501056	1501063
UN	808	.	REL606	1501246	1501266
UN	809	.	REL606	1501287	1501292
UN	810	.	REL606	1501581	1501597
UN	811	.	REL606	1501627	1501648
UN	812	.	REL606	1501725	1501727
UN	813	.	REL606	1501802	1501805
UN	814	.	REL606	1501992	1501993
UN	815	.	REL606	1502246	1502246
UN	816	.	REL606	1503089	1503089
UN	817	.	REL606	1503203	1503203
UN	818	.	REL606	1503206	1503206
UN	819	.	REL606	1503421	1503458
UN	820	.	REL606	1503614	1503620
UN	821	.	REL606	1506828	1506831
UN	822	.	REL606	1513418	1513418
UN	823	.	REL606	1514340	1514340
UN	824	.	REL606	1514343	1514350
UN	825	.	REL606	1520310	1520310
UN	826	.	REL606	1526377	1526378
UN	827	.	REL606	1526382	1526382
UN	828	.	REL606	1531959	1531969
UN	829	.	REL606	1540171	1540175
UN	830	.	REL606	1541290	1541291
UN	831	.	REL606	1542867	1542868
UN	832	.	REL606	1544737	1544746
UN	833	.	REL606	1546743	1546746
UN	834	.	REL606	1546749	1546749
UN	835	.	REL606	1555374	1555379
UN	836	.	REL606	1602486	1602494
UN	837	.	REL606	1605700	1605700
UN	838	.	REL606	1606694	1606694
UN	839	.	REL606	1606856	1606866
UN	840	.	REL606	1606923	1606944
UN	841	.	REL606	1606946	1606946
UN	842	.	REL606	1606948	1606957
UN	843	.	REL606	1607213	1607248
UN	844	.	REL606	1607250	1607254
UN	845	.	REL606	1607397	1607408
UN	846	.	REL606	1607734	1607747
UN	847	.	REL606	1607779	1607791
UN	848	.	REL606	1607856	1607856
UN	849	.	REL606	1607859	1607870
UN	850	.	REL606	1607874	1607901
UN	851	.	REL606	1607963	1607996
UN	852	.	REL606	1608092	1608126
UN	853	.	REL606	1608156	1608162
UN	854	.	REL606	1608224	1608262
UN	855	.	REL606	1608348	1608350
UN	856	.	REL606	1608365	1608409
UN	857	.	REL606	1608445	1608448
UN	858	.	REL606	1608505	1608509
UN	859	.	REL606	1608679	1608679
UN	860	.	REL606	1608686	1608700
UN	861	.	REL606	1608744	1608749
UN	862	.	REL606	1608943	1608944
UN	863	.	REL606	1609049	1609051
UN	864	.	REL606	1609066	1609066
UN	865	.	REL606	1609107	1609107
UN	866	.	REL606	1609109	1609137
UN	867	.	REL606	1609172	1615471
UN	868	.	REL606	1615618	1615619
UN	869	.	REL606	1615622	1615631
UN	870	.	REL606	1615889	1615898
UN	871	.	REL606	1615971	1615977
UN	872	.	REL606	1616146	1616146
UN	873	.	REL606	1616243	1616244
UN	874	.	REL606	1616285	1616285
UN	875	.	REL606	1616343	1616351
UN	876	.	REL606	1616384	1616389
UN	877	.	REL606	1616642	1616642
UN	878	.	REL606	1616687	1616688
UN	879	.	REL606	1619587	1619590
UN	880	.	REL606	1629291	1629291
UN	881	.	REL606	1632921	1632927
UN	882	.	REL606	1634634	1634639
UN	883	.	REL606	1634774	1634782
UN	884	.	REL606	1636034	1636040
UN	885	.	REL606	1646089	1646094
UN	886	.	REL606	1647970	1647984
UN	887	.	REL606	1652423	1652429
UN	888	.	REL606	1652859	1652871
UN	889	.	REL606	1655388	1655397
UN	890	.	REL606	1662206	1662211
UN	891	.	REL606	1675343	1675343
UN	892	.	REL606	1682451	1682466
UN	893	.	REL606	1685887	1686075
UN	894	.	REL606	1688990	1688990
UN	895	.	REL606	1693652	1693654
UN	896	.	REL606	1700396	1700396
UN	897	.	REL606	1703906	1703908
UN	898	.	REL606	1704974	1704974
UN	899	.	REL606	1705348	1705353
UN	900	.	REL606	1710827	1710829
UN	901	.	REL606	1710832	1710832
UN	902	.	REL606	1710834	1710834
UN	903	.	REL606	1733139	1733148
UN	904	.	REL606	1733683	1733683
UN	905	.	REL606	1737955	1737955
UN	906	.	REL606	1755374	1755374
UN	907	.	REL606	1770087	1770088
UN	908	.	REL606	1774943	1774944
UN	909	.	REL606	1790116	1790129
UN	910	.	REL606	1790684	1790687
UN	911	.	REL606	1792566	1792572
UN	912	.	REL606	1810681	1810683
UN	913	.	REL606	1811325	1811332
UN	914	.	REL606	1818456	1818457
UN	915	.	REL606	1819579	1819585
UN	916	.	REL606	1827263	1827264
UN	917	.	REL606	1827378	1827383
UN	918	.	REL606	1848198	1848199
UN	919	.	REL606	1849925	1849925
UN	920	.	REL606	1857235	1857235
UN	921	.	REL606	1860496	1860496
UN	922	.	REL606	1864078	1864078
UN	923	.	REL606	1865050	1865056
UN	924	.	REL606	1869695	1869696
UN	925	.	REL606	1872448	1872460
UN	926	.	REL606	1875006	1875006
UN	927	.	REL606	1876363	1876363
UN	928	.	REL606	1881603	1881609
UN	929	.	REL606	1883343	1883352
UN	930	.	REL606	1888146	1888153
UN	931	.	REL606	1890246	1890251
UN	932	.	REL606	1891041	1891043
UN	933	.	REL606	1891045	1891045
UN	934	.	REL606	1895194	1895202
UN	935	.	REL606	1896691	1896698
UN	936	.	REL606	1908944	1908948
UN	937	.	REL606	1918371	1918372
UN	938	.	REL606	1985248	1985261
UN	939	.	REL606	1991320	1991320
UN	940	.	REL606	1991322	1991322
UN	941	.	REL606	1991324	1991324
UN	942	.	REL606	1991326	1991326
UN	943	.	REL606	2006503	2006506
UN	944	.	REL606	2018414	2018414
UN	945	.	REL606	2020124	2020129
UN	946	.	REL606	2024365	2024374
UN	947	.	REL606	2031327	2031328
UN	948	.	REL606	2031961	2031977
UN	949	.	REL606	2032099	2032099
UN	950	.	REL606	2032347	2032360
UN	951	.	REL606	2032709	2045243
UN	952	.	REL606	2045258	2045258
UN	953	.	REL606	2045266	2045266
UN	954	.	REL606	2045275	2045534
UN	955	.	REL606	2045536	2045536
UN	956	.	REL606	2045543	2045543
UN	957	.	REL606	2045549	2045549
UN	958	.	REL606	2045565	2054839
UN	959	.	REL606	2054871	2054888
UN	960	.	REL606	2054890	2054891
UN	961	.	REL606	2054906	2054947
UN	962	.	REL606	2054982	2055045
UN	963	.	REL606	2055093	2055124
UN	964	.	REL606	2055130	2055146
UN	965	.	REL606	2055179	2055257
UN	966	.	REL606	2055263	2055264
UN	967	.	REL606	2055272	2055308
UN	968	.	REL606	2055335	2055580
UN	969	.	REL606	2055582	2055582
UN	970	.	REL606	2055592	2055592
UN	971	.	REL606	2055597	2055597
UN	972	.	REL606	2055599	2055599
UN	973	.	REL606	2055610	2055613
UN	974	.	REL606	2055653	2055653
UN	975	.	REL606	2055661	2055696
UN	976	.	REL606	2055705	2055705
UN	977	.	REL606	2055707	2055708
UN	978	.	REL606	2055711	2055711
UN	979	.	REL606	2055713	2055713
UN	980	.	REL606	2055722	2055722
UN	981	.	REL606	2055725	2055779
UN	982	.	REL606	2055821	2055894
UN	983	.	REL606	2055896	2055896
UN	984	.	REL606	2055950	2055959
UN	985	.	REL606	2057848	2057849
UN	986	.	REL606	2058837	2058837
UN	987	.	REL606	2060974	2060979
UN	988	.	REL606	2077218	2077226
UN	989	.	REL606	2079651	2079651
UN	990	.	REL606	2081511	2081513
UN	991	.	REL606	2081516	2081516
UN	992	.	REL606	2085980	2085985
UN	993	.	REL606	2086104	2086107
UN	994	.	REL606	2086229	2086231
UN	995	.	REL606	2086308	2086314
UN	996	.	REL606	2086316	2086317
UN	997	.	REL606	2086512	2122428
UN	998	.	REL606	2122900	2122920
UN	999	.	REL606	2125176	2125183
UN	1000	.	REL606	2131939	2131947
UN	1001	.	REL606	2135537	2135537
UN	1002	.	REL606	2138093	2138095
UN	1003	.	REL606	2138701	2138701
UN	1004	.	REL606	2147329	2147329
UN	1005	.	REL606	2148249	2148250
UN	1006	.	REL606	2156893	2156896
UN	1007	.	REL606	2156898	2156898
UN	1008	.	REL606	2156987	2156994
UN	1009	.	REL606	2157884	2157891
UN	1010	.	REL606	2161801	2161801
UN	1011	.	REL606	2165278	2165283
UN	1012	.	REL606	2170248	2170252
UN	1013	.	REL606	2174160	2174164
UN	1014	.	REL606	2180032	2180032
UN	1015	.	REL606	2180034	2180034
UN	1016	.	REL606	2180233	2180236
UN	1017	.	REL606	2204484	2204493
UN	1018	.	REL606	2207463	2207465
UN	1019	.	REL606	2215477	2215477
UN	1020	.	REL606	2215597	2215602
UN	1021	.	REL606	2233420	2233420
UN	1022	.	REL606	2240633	2240636
UN	1023	.	REL606	2247225	2247231
UN	1024	.	REL606	2247369	2247369
UN	1025	.	REL606	2247499	2247505
UN	1026	.	REL606	2249892	2249892
UN	1027	.	REL606	2252684	2252684
UN	1028	.	REL606	2252810	2252810
UN	1029	.	REL606	2254458	2254458
UN	1030	.	REL606	2254464	2254638
UN	1031	.	REL606	2254695	2255049
UN	1032	.	REL606	2259523	2259523
UN	1033	.	REL606	2260782	2260782
UN	1034	.	REL606	2264099	2264106
UN	1035	.	REL606	2268783	2268793
UN	1036	.	REL606	2279689	2279689
UN	1037	.	REL606	2281331	2281334
UN	1038	.	REL606	2289040	2289041
UN	1039	.	REL606	2294958	2294959
UN	1040	.	REL606	2300970	2300970
UN	1041	.	REL606	2306959	2306965
UN	1042	.	REL606	2313096	2313096
UN	1043	.	REL606	2318033	2318033
UN	1044	.	REL606	2330839	2330839
UN	1045	.	REL606	2335121	2335123
UN	1046	.	REL606	2335517	2335523
UN	1047	.	REL606	2338936	2338937
UN	1048	.	REL606	2340469	2340470
UN	1049	.	REL606	2346932	2346938
UN	1050	.	REL606	2358334	2358342
UN	1051	.	REL606	2367468	2367469
UN	1052	.	REL606	2378118	2378118
UN	1053	.	REL606	2378330	2378331
UN	1054	.	REL606	2382501	2382504
UN	1055	.	REL606	2389205	2389208
UN	1056	.	REL606	2391624	2391624
UN	1057	.	REL606	2392860	2392860
UN	1058	.	REL606	2395221	2395228
UN	1059	.	REL606	2398666	2398669
UN	1060	.	REL606	2403653	2403662
UN	1061	.	REL606	2404173	2404174
UN	1062	.	REL606	2404260	2404276
UN	1063	.	REL606	2407941	2407951
UN	1064	.	REL606	2410144	2410151
UN	1065	.	REL606	2450938	2450963
UN	1066	.	REL606	2451057	2451078
UN	1067	.	REL606	2453831	2453868
UN	1068	.	REL606	2453952	2453979
UN	1069	.	REL606	2454074	2454103
UN	1070	.	REL606	2461637	2461641
UN	1071	.	REL606	2472454	2472457
UN	1072	.	REL606	2481997	2481997
UN	1073	.	REL606	2484100	2484106
UN	1074	.	REL606	2488882	2488916
UN	1075	.	REL606	2488987	2489013
UN	1076	.	REL606	2491093	2491103
UN	1077	.	REL606	2492057	2492062
UN	1078	.	REL606	2496797	2496799
UN	1079	.	REL606	2496801	2496802
UN	1080	.	REL606	2496809	2496809
UN	1081	.	REL606	2498235	2498241
UN	1082	.	REL606	2502471	2502498
UN	1083	.	REL606	2503338	2503338
UN	1084	.	REL606	2503340	2503340
UN	1085	.	REL606	2509556	2509561
UN	1086	.	REL606	2510735	2510735
UN	1087	.	REL606	2523585	2523585
UN	1088	.	REL606	2523588	2523588
UN	1089	.	REL606	2523592	2523592
UN	1090	.	REL606	2525388	2525388
UN	1091	.	REL606	2531911	2531916
UN	1092	.	REL606	2532131	2532144
UN	1093	.	REL606	2548780	2548781
UN	1094	.	REL606	2548968	2548971
UN	1095	.	REL606	2553409	2553410
UN	1096	.	REL606	2553414	2553415
UN	1097	.	REL606	2557898	2557899
UN	1098	.	REL606	2557906	2557906
UN	1099	.	REL606	2559720	2559722
UN	1100	.	REL606	2560962	2560964
UN	1101	.	REL606	2568334	2568335
UN	1102	.	REL606	2573100	2573112
UN	1103	.	REL606	2578893	2578895
UN	1104	.	REL606	2583073	2583263
UN	1105	.	REL606	2584958	2584958
UN	1106	.	REL606	2584962	2584984
UN	1107	.	REL606	2585357	2585360
UN	1108	.	REL606	2589158	2589158
UN	1109	.	REL606	2597735	2597740
UN	1110	.	REL606	2609491	2609493
UN	1111	.	REL606	2615844	2615845
UN	1112	.	REL606	2618447	2618474
UN	1113	.	REL606	2628948	2628953
UN	1114	.	REL606	2632949	2632949
UN	1115	.	REL606	2638808	2638811
UN	1116	.	REL606	2641033	2641034
UN	1117	.	REL606	2641781	2641794
UN	1118	.	REL606	2642080	2642095
UN	1119	.	REL606	2645876	2645876
UN	1120	.	REL606	2647678	2647683
UN	1121	.	REL606	2647753	2647762
UN	1122	.	REL606	2647896	2647912
UN	1123	.	REL606	2648026	2648041
UN	1124	.	REL606	2648124	2648124
UN	1125	.	REL606	2648179	2648179
UN	1126	.	REL606	2648216	2648216
UN	1127	.	REL606	2648436	2648436
UN	1128	.	REL606	2648597	2648597
UN	1129	.	REL606	2648599	2648599
UN	1130	.	REL606	2648604	2648605
UN	1131	.	REL606	2648608	2648608
UN	1132	.	REL606	2649235	2649240
UN	1133	.	REL606	2649580	2649583
UN	1134	.	REL606	2650242	2650250
UN	1135	.	REL606	2651200	2651224
UN	1136	.	REL606	2651273	2651273
UN	1137	.	REL606	2651358	2651358
UN	1138	.	REL606	2651677	2651680
UN	1139	.	REL606	2651840	2651855
UN	1140	.	REL606	2651919	2651921
UN	1141	.	REL606	2652013	2652019
UN	1142	.	REL606	2652092	2652094
UN	1143	.	REL606	2652198	2652215
UN	1144	.	REL606	2652451	2652451
UN	1145	.	REL606	2652772	2652783
UN	1146	.	REL606	2658093	2658093
UN	1147	.	REL606	2658318	2658318
UN	1148	.	REL606	2658320	2658322
UN	1149	.	REL606	2658324	2658324
UN	1150	.	REL606	2669890	2669907
UN	1151	.	REL606	2677080	2677080
UN	1152	.	REL606	2678785	2678790
UN	1153	.	REL606	2679181	2679182
UN	1154	.	REL606	2685193	2685197
UN	1155	.	REL606	2686127	2686127
UN	1156	.	REL606	2688839	2688846
UN	1157	.	REL606	2692688	2692688
UN	1158	.	REL606	2697950	2697950
UN	1159	.	REL606	2698131	2698132
UN	1160	.	REL606	2698898	2698914
UN	1161	.	REL606	2706346	2706347
UN	1162	.	REL606	2710013	2710017
UN	1163	.	REL606	2710019	2710019
UN	1164	.	REL606	2712664	2712699
UN	1165	.	REL606	2712793	2712817
UN	1166	.	REL606	2712939	2712994
UN	1167	.	REL606	2713001	2713002
UN	1168	.	REL606	2713010	2713010
UN	1169	.	REL606	2713083	2713131
UN	1170	.	REL606	2713203	2713203
UN	1171	.	REL606	2713208	2713232
UN	1172	.	REL606	2713353	2713378
UN	1173	.	REL606	2718054	2718054
UN	1174	.	REL606	2721334	2721339
UN	1175	.	REL606	2724940	2724948
UN	1176	.	REL606	2725121	2725131
UN	1177	.	REL606	2733940	2733940
UN	1178	.	REL606	2738460	2738476
UN	1179	.	REL606	2738907	2738918
UN	1180	.	REL606	2743151	2743152
UN	1181	.	REL606	2743938	2743939
UN	1182	.	REL606	2743943	2743943
UN	1183	.	REL606	2746540	2746543
UN	1184	.	REL606	2751570	2751581
UN	1185	.	REL606	2756303	2756303
UN	1186	.	REL606	2764827	2764834
UN	1187	.	REL606	2769333	2769339
UN	1188	.	REL606	2772902	2772907
UN	1189	.	REL606	2773312	2773317
UN	1190	.	REL606	2773496	2773515
UN	1191	.	REL606	2773597	2773600
UN	1192	.	REL606	2773721	2773770
UN	1193	.	REL606	2773776	2773782
UN	1194	.	REL606	2773925	2773930
UN	1195	.	REL606	2774014	2774025
UN	1196	.	REL606	2774112	2774113
UN	1197	.	REL606	2786189	2786200
UN	1198	.	REL606	2791131	2791133
UN	1199	.	REL606	2791896	2791896
UN	1200	.	REL606	2791898	2791898
UN	1201	.	REL606	2792991	2793002
UN	1202	.	REL606	2793038	2793038
UN	1203	.	REL606	2793040	2793042
UN	1204	.	REL606	2799228	2799233
UN	1205	.	REL606	2800013	2800024
UN	1206	.	REL606	2800547	2800547
UN	1207	.	REL606	2800549	2800551
UN	1208	.	REL606	2810106	2810106
UN	1209	.	REL606	2810371	2810385
UN	1210	.	REL606	2811108	2811108
UN	1211	.	REL606	2815225	2815235
UN	1212	.	REL606	2822710	2822719
UN	1213	.	REL606	2826640	2826647
UN	1214	.	REL606	2828174	2828181
UN	1215	.	REL606	2828384	2828385
UN	1216	.	REL606	2831458	2831464
UN	1217	.	REL606	2831468	2831468
UN	1218	.	REL606	2831474	2831474
UN	1219	.	REL606	2836690	2836699
UN	1220	.	REL606	2839624	2839625
UN	1221	.	REL606	2840869	2840875
UN	1222	.	REL606	2840977	2840980
UN	1223	.	REL606	2840982	2840982
UN	1224	.	REL606	2842026	2842058
UN	1225	.	REL606	2842126	2842169
UN	1226	.	REL606	2842236	2842281
UN	1227	.	REL606	2843732	2843734
UN	1228	.	REL606	2844584	2844585
UN	1229	.	REL606	2846255	2846262
UN	1230	.	REL606	2848978	2848978
UN	1231	.	REL606	2858932	2858939
UN	1232	.	REL606	2874425	2874430
UN	1233	.	REL606	2875068	2875072
UN	1234	.	REL606	2875373	2875373
UN	1235	.	REL606	2879417	2879417
UN	1236	.	REL606	2879419	2879419
UN	1237	.	REL606	2879421	2879423
UN	1238	.	REL606	2879425	2879427
UN	1239	.	REL606	2891320	2891327
UN	1240	.	REL606	2899617	2899622
UN	1241	.	REL606	2918574	2918581
UN	1242	.	REL606	2926996	2926997
UN	1243	.	REL606	2930138	2930138
UN	1244	.	REL606	2931790	2931795
UN	1245	.	REL606	2933223	2933231
UN	1246	.	REL606	2935487	2935488
UN	1247	.	REL606	2942553	2942553
UN	1248	.	REL606	2945515	2945520
UN	1249	.	REL606	2951039	2951041
UN	1250	.	REL606	2952366	2952378
UN	1251	.	REL606	2953166	2953166
UN	1252	.	REL606	2956013	2956013
UN	1253	.	REL606	2972145	2972147
UN	1254	.	REL606	2974305	2974306
UN	1255	.	REL606	2983334	2983339
UN	1256	.	REL606	2990097	2990105
UN	1257	.	REL606	2996107	2996111
UN	1258	.	REL606	2996113	2996122
UN	1259	.	REL606	3001862	3001866
UN	1260	.	REL606	3001869	3001869
UN	1261	.	REL606	3004614	3004614
UN	1262	.	REL606	3006233	3006233
UN	1263	.	REL606	3008652	3008654
UN	1264	.	REL606	3010377	3010377
UN	1265	.	REL606	3015774	3035122
UN	1266	.	REL606	3038932	3038935
UN	1267	.	REL606	3042913	3042921
UN	1268	.	REL606	3045458	3045465
UN	1269	.	REL606	3045752	3045760
UN	1270	.	REL606	3049232	3049233
UN	1271	.	REL606	3056291	3056298
UN	1272	.	REL606	3061161	3061167
UN	1273	.	REL606	3064549	3064550
UN	1274	.	REL606	3069433	3069438
UN	1275	.	REL606	3074441	3074445
UN	1276	.	REL606	3074692	3074695
UN	1277	.	REL606	3079896	3079900
UN	1278	.	REL606	3080090	3080093
UN	1279	.	REL606	3080096	3080104
UN	1280	.	REL606	3080187	3080221
UN	1281	.	REL606	3080269	3080298
UN	1282	.	REL606	3080301	3080301
UN	1283	.	REL606	3088660	3088660
UN	1284	.	REL606	3091827	3091836
UN	1285	.	REL606	3093624	3093631
UN	1286	.	REL606	3093633	3093637
UN	1287	.	REL606	3110527	3110527
UN	1288	.	REL606	3116658	3116672
UN	1289	.	REL606	3117243	3117250
UN	1290	.	REL606	3127684	3127688
UN	1291	.	REL606	3130917	3130917
UN	1292	.	REL606	3131645	3131652
UN	1293	.	REL606	3133479	3133479
UN	1294	.	REL606	3134567	3134567
UN	1295	.	REL606	3134574	3134574
UN	1296	.	REL606	3136026	3136047
UN	1297	.	REL606	3143811	3143813
UN	1298	.	REL606	3148534	3148534
UN	1299	.	REL606	3154911	3154914
UN	1300	.	REL606	3158099	3158106
UN	1301	.	REL606	3161039	3161039
UN	1302	.	REL606	3162143	3162146
UN	1303	.	REL606	3162517	3162522
UN	1304	.	REL606	3164186	3164191
UN	1305	.	REL606	3171342	3171343
UN	1306	.	REL606	3171345	3171345
UN	1307	.	REL606	3171351	3171351
UN	1308	.	REL606	3172554	3172555
UN	1309	.	REL606	3172645	3172649
UN	1310	.	REL606	3172652	3172652
UN	1311	.	REL606	3186531	3186531
UN	1312	.	REL606	3186811	3186816
UN	1313	.	REL606	3191698	3191699
UN	1314	.	REL606	3192260	3192263
UN	1315	.	REL606	3193567	3193584
UN	1316	.	REL606	3194418	3194420
UN	1317	.	REL606	3196683	3196693
UN	1318	.	REL606	3203380	3203383
UN	1319	.	REL606	3204173	3204184
UN	1320	.	REL606	3210522	3210528
UN	1321	.	REL606	3226605	3226606
UN	1322	.	REL606	3234841	3234841
UN	1323	.	REL606	3239081	3239082
UN	1324	.	REL606	3245879	3245880
UN	1325	.	REL606	3252089	3252089
UN	1326	.	REL606	3253206	3253206
UN	1327	.	REL606	3257723	3257732
UN	1328	.	REL606	3259252	3259252
UN	1329	.	REL606	3260565	3260570
UN	1330	.	REL606	3261728	3261728
UN	1331	.	REL606	3267951	3267954
UN	1332	.	REL606	3283428	3283429
UN	1333	.	REL606	3288929	3288931
UN	1334	.	REL606	3288937	3288938
UN	1335	.	REL606	3288941	3288961
UN	1336	.	REL606	3290541	3290541
UN	1337	.	REL606	3291928	3291942
UN	1338	.	REL606	3292666	3292666
UN	1339	.	REL606	3294831	3294833
UN	1340	.	REL606	3294835	3294835
UN	1341	.	REL606	3306276	3306277
UN	1342	.	REL606	3307079	3307081
UN	1343	.	REL606	3307590	3307593
UN	1344	.	REL606	3308647	3308649
UN	1345	.	REL606	3310392	3310392
UN	1346	.	REL606	3310402	3310402
UN	1347	.	REL606	3310405	3310405
UN	1348	.	REL606	3310407	3310407
UN	1349	.	REL606	3310410	3310410
UN	1350	.	REL606	3314094	3314098
UN	1351	.	REL606	3314604	3314609
UN	1352	.	REL606	3315720	3315720
UN	1353	.	REL606	3315730	3315730
UN	1354	.	REL606	3316284	3316284
UN	1355	.	REL606	3317223	3317227
UN	1356	.	REL606	3318115	3318115
UN	1357	.	REL606	3319380	3319381
UN	1358	.	REL606	3320073	3320133
UN	1359	.	REL606	3320183	3320223
UN	1360	.	REL606	3333567	3333570
UN	1361	.	REL606	3334177	3334193
UN	1362	.	REL606	3336824	3336829
UN	1363	.	REL606	3351120	3351123
UN	1364	.	REL606	3351163	3351175
UN	1365	.	REL606	3351345	3351391
UN	1366	.	REL606	3351594	3351635
UN	1367	.	REL606	3351687	3351690
UN	1368	.	REL606	3351748	3351749
UN	1369	.	REL606	3351903	3351903
UN	1370	.	REL606	3352009	3352009
UN	1371	.	REL606	3352011	3352011
UN	1372	.	REL606	3352016	3352016
UN	1373	.	REL606	3352018	3352018
UN	1374	.	REL606	3352026	3352045
UN	1375	.	REL606	3352179	3352179
UN	1376	.	REL606	3352213	3352216
UN	1377	.	REL606	3352436	3352436
UN	1378	.	REL606	3352467	3352476
UN	1379	.	REL606	3352541	3352542
UN	1380	.	REL606	3352594	3352606
UN	1381	.	REL606	3354134	3354137
UN	1382	.	REL606	3354413	3354426
UN	1383	.	REL606	3354834	3354838
UN	1384	.	REL606	3355003	3355008
UN	1385	.	REL606	3355052	3355056
UN	1386	.	REL606	3355140	3355156
UN	1387	.	REL606	3355376	3355388
UN	1388	.	REL606	3355391	3355391
UN	1389	.	REL606	3355393	3355394
UN	1390	.	REL606	3355509	3355509
UN	1391	.	REL606	3355511	3355514
UN	1392	.	REL606	3355840	3355846
UN	1393	.	REL606	3355917	3355917
UN	1394	.	REL606	3355950	3355985
UN	1395	.	REL606	3356022	3356022
UN	1396	.	REL606	3356036	3356042
UN	1397	.	REL606	3356074	3356093
UN	1398	.	REL606	3356125	3356128
UN	1399	.	REL606	3356137	3356137
UN	1400	.	REL606	3356312	3356312
UN	1401	.	REL606	3356449	3356459
UN	1402	.	REL606	3356583	3356583
UN	1403	.	REL606	3356804	3356843
UN	1404	.	REL606	3364756	3364756
UN	1405	.	REL606	3364758	3364758
UN	1406	.	REL606	3367486	3367486
UN	1407	.	REL606	3368191	3368199
UN	1408	.	REL606	3369527	3369532
UN	1409	.	REL606	3379132	3379138
UN	1410	.	REL606	3379947	3379955
UN	1411	.	REL606	3380977	3380979
UN	1412	.	REL606	3388794	3388794
UN	1413	.	REL606	3393861	3393866
UN	1414	.	REL606	3400479	3400479
UN	1415	.	REL606	3400481	3400484
UN	1416	.	REL606	3400487	3400487
UN	1417	.	REL606	3401861	3401866
UN	1418	.	REL606	3404494	3404499
UN	1419	.	REL606	3409788	3409803
UN	1420	.	REL606	3411681	3411687
UN	1421	.	REL606	3419607	3419610
UN	1422	.	REL606	3419612	3419612
UN	1423	.	REL606	3419922	3419922
UN	1424	.	REL606	3420001	3420001
UN	1425	.	REL606	3430728	3430734
UN	1426	.	REL606	3432712	3432722
UN	1427	.	REL606	3432750	3432751
UN	1428	.	REL606	3434271	3434271
UN	1429	.	REL606	3440474	3440478
UN	1430	.	REL606	3440987	3440992
UN	1431	.	REL606	3445698	3445698
UN	1432	.	REL606	3445705	3445705
UN	1433	.	REL606	3445709	3445709
UN	1434	.	REL606	3448319	3448319
UN	1435	.	REL606	3449476	3449477
UN	1436	.	REL606	3451484	3451484
UN	1437	.	REL606	3456070	3456081
UN	1438	.	REL606	3456926	3456929
UN	1439	.	REL606	3458712	3458718
UN	1440	.	REL606	3459929	3459931
UN	1441	.	REL606	3463181	3463185
UN	1442	.	REL606	3465001	3465002
UN	1443	.	REL606	3474629	3474634
UN	1444	.	REL606	3474855	3474863
UN	1445	.	REL606	3478737	3478739
UN	1446	.	REL606	3488470	3488470
UN	1447	.	REL606	3489749	3489758
UN	1448	.	REL606	3492925	3492930
UN	1449	.	REL606	3493742	3493745
UN	1450	.	REL606	3511244	3511244
UN	1451	.	REL606	3518572	3518591
UN	1452	.	REL606	3525462	3525473
UN	1453	.	REL606	3525616	3525622
UN	1454	.	REL606	3526228	3526230
UN	1455	.	REL606	3535169	3535169
UN	1456	.	REL606	3535661	3535661
UN	1457	.	REL606	3538149	3538152
UN	1458	.	REL606	3538157	3538158
UN	1459	.	REL606	3538160	3538162
UN	1460	.	REL606	3538167	3538167
UN	1461	.	REL606	3538296	3538298
UN	1462	.	REL606	3538301	3538301
UN	1463	.	REL606	3538303	3538304
UN	1464	.	REL606	3539408	3539411
UN	1465	.	REL606	3545000	3545000
UN	1466	.	REL606	3545006	3545008
UN	1467	.	REL606	3545087	3545092
UN	1468	.	REL606	3549178	3549180
UN	1469	.	REL606	3549225	3549225
UN	1470	.	REL606	3549934	3549935
UN	1471	.	REL606	3549937	3550088
UN	1472	.	REL606	3550154	3550154
UN	1473	.	REL606	3550225	3550260
UN	1474	.	REL606	3550294	3550299
UN	1475	.	REL606	3550302	3550316
UN	1476	.	REL606	3550319	3550319
UN	1477	.	REL606	3550325	3550382
UN	1478	.	REL606	3550414	3550431
UN	1479	.	REL606	3550448	3550448
UN	1480	.	REL606	3550452	3550452
UN	1481	.	REL606	3550454	3550454
UN	1482	.	REL606	3550456	3550486
UN	1483	.	REL606	3550603	3550609
UN	1484	.	REL606	3550667	3550672
UN	1485	.	REL606	3550748	3550749
UN	1486	.	REL606	3550755	3550755
UN	1487	.	REL606	3550855	3550855
UN	1488	.	REL606	3550953	3550953
UN	1489	.	REL606	3551037	3551039
UN	1490	.	REL606	3551041	3551042
UN	1491	.	REL606	3551045	3551045
UN	1492	.	REL606	3551290	3551297
UN	1493	.	REL606	3551330	3551341
UN	1494	.	REL606	3551386	3551409
UN	1495	.	REL606	3551411	3551411
UN	1496	.	REL606	3551418	3551418
UN	1497	.	REL606	3551420	3551420
UN	1498	.	REL606	3551666	3551671
UN	1499	.	REL606	3551742	3551755
UN	1500	.	REL606	3552034	3552037
UN	1501	.	REL606	3552257	3552319
UN	1502	.	REL606	3552325	3552325
UN	1503	.	REL606	3552372	3552397
UN	1504	.	REL606	3552427	3552454
UN	1505	.	REL606	3552483	3552502
UN	1506	.	REL606	3552534	3552543
UN	1507	.	REL606	3552684	3552714
UN	1508	.	REL606	3552746	3552791
UN	1509	.	REL606	3552809	3552810
UN	1510	.	REL606	3552812	3552851
UN	1511	.	REL606	3552863	3552863
UN	1512	.	REL606	3552876	3552900
UN	1513	.	REL606	3552940	3552961
UN	1514	.	REL606	3552964	3552964
UN	1515	.	REL606	3552966	3552975
UN	1516	.	REL606	3552978	3552978
UN	1517	.	REL606	3552980	3552980
UN	1518	.	REL606	3552982	3553021
UN	1519	.	REL606	3553081	3553158
UN	1520	.	REL606	3553222	3553223
UN	1521	.	REL606	3553239	3553257
UN	1522	.	REL606	3553313	3553313
UN	1523	.	REL606	3553458	3553464
UN	1524	.	REL606	3553504	3553524
UN	1525	.	REL606	3553849	3553857
UN	1526	.	REL606	3554643	3554660
UN	1527	.	REL606	3555317	3555323
UN	1528	.	REL606	3555512	3555521
UN	1529	.	REL606	3555909	3555917
UN	1530	.	REL606	3559978	3559978
UN	1531	.	REL606	3559981	3559982
UN	1532	.	REL606	3560268	3560270
UN	1533	.	REL606	3560690	3560692
UN	1534	.	REL606	3563577	3563592
UN	1535	.	REL606	3568951	3568951
UN	1536	.	REL606	3568955	3568955
UN	1537	.	REL606	3571973	3571974
UN	1538	.	REL606	3574853	3574853
UN	1539	.	REL606	3577450	3577457
UN	1540	.	REL606	3577459	3577459
UN	1541	.	REL606	3577461	3577461
UN	1542	.	REL606	3578807	3578812
UN	1543	.	REL606	3579038	3579043
UN	1544	.	REL606	3581354	3581363
UN	1545	.	REL606	3584029	3584040
UN	1546	.	REL606	3586398	3586402
UN	1547	.	REL606	3588821	3588828
UN	1548	.	REL606	3591726	3591726
UN	1549	.	REL606	3592534	3592536
UN	1550	.	REL606	3595812	3595823
UN	1551	.	REL606	3595867	3595880
UN	1552	.	REL606	3596039	3596042
UN	1553	.	REL606	3596454	3596460
UN	1554	.	REL606	3605609	3605617
UN	1555	.	REL606	3607821	3607822
UN	1556	.	REL606	3607924	3607931
UN	1557	.	REL606	3612096	3612096
UN	1558	.	REL606	3619846	3619863
UN	1559	.	REL606	3619948	3619948
UN	1560	.	REL606	3619952	3619953
UN	1561	.	REL606	3619963	3619964
UN	1562	.	REL606	3620197	3620204
UN	1563	.	REL606	3621943	3621946
UN	1564	.	REL606	3624668	3624669
UN	1565	.	REL606	3629408	3629408
UN	1566	.	REL606	3629440	3629455
UN	1567	.	REL606	3629499	3629538
UN	1568	.	REL606	3629676	3629757
UN	1569	.	REL606	3629824	3629891
UN	1570	.	REL606	3630034	3630041
UN	1571	.	REL606	3630159	3630170
UN	1572	.	REL606	3630320	3630371
UN	1573	.	REL606	3630406	3630424
UN	1574	.	REL606	3630480	3630529
UN	1575	.	REL606	3630642	3630723
UN	1576	.	REL606	3635655	3635658
UN	1577	.	REL606	3637433	3637433
UN	1578	.	REL606	3637689	3637689
UN	1579	.	REL606	3638833	3638833
UN	1580	.	REL606	3638835	3638835
UN	1581	.	REL606	3638839	3638840
UN	1582	.	REL606	3638842	3638899
UN	1583	.	REL606	3639014	3639067
UN	1584	.	REL606	3645600	3645602
UN	1585	.	REL606	3663902	3663910
UN	1586	.	REL606	3671079	3671079
UN	1587	.	REL606	3678825	3678826
UN	1588	.	REL606	3681260	3681262
UN	1589	.	REL606	3681264	3681264
UN	1590	.	REL606	3688142	3688151
UN	1591	.	REL606	3691791	3691791
UN	1592	.	REL606	3691793	3691793
UN	1593	.	REL606	3695408	3695408
UN	1594	.	REL606	3697221	3697245
UN	1595	.	REL606	3697422	3697428
UN	1596	.	REL606	3697485	3697485
UN	1597	.	REL606	3697574	3697587
UN	1598	.	REL606	3697600	3697605
UN	1599	.	REL606	3697666	3697669
UN	1600	.	REL606	3697751	3697752
UN	1601	.	REL606	3697801	3697804
UN	1602	.	REL606	3697806	3697807
UN	1603	.	REL606	3697813	3697813
UN	1604	.	REL606	3697815	3697815
UN	1605	.	REL606	3698034	3698046
UN	1606	.	REL606	3698197	3698202
UN	1607	.	REL606	3698242	3698249
UN	1608	.	REL606	3698256	3698258
UN	1609	.	REL606	3699492	3699493
UN	1610	.	REL606	3699743	3699744
UN	1611	.	REL606	3700190	3700196
UN	1612	.	REL606	3700226	3700235
UN	1613	.	REL606	3700281	3700386
UN	1614	.	REL606	3700463	3700508
UN	1615	.	REL606	3700564	3700570
UN	1616	.	REL606	3701943	3701988
UN	1617	.	REL606	3702052	3702088
UN	1618	.	REL606	3702094	3702094
UN	1619	.	REL606	3702101	3702101
UN	1620	.	REL606	3702111	3702132
UN	1621	.	REL606	3702230	3702259
UN	1622	.	REL606	3702305	3702316
UN	1623	.	REL606	3703026	3703031
UN	1624	.	REL606	3705356	3705356
UN	1625	.	REL606	3705359	3705359
UN	1626	.	REL606	3706098	3706105
UN	1627	.	REL606	3708111	3708111
UN	1628	.	REL606	3714883	3714894
UN	1629	.	REL606	3715119	3715133
UN	1630	.	REL606	3715922	3715922
UN	1631	.	REL606	3715927	3715927
UN	1632	.	REL606	3719707	3719728
UN	1633	.	REL606	3720128	3720128
UN	1634	.	REL606	3720130	3720131
UN	1635	.	REL606	3720133	3720133
UN	1636	.	REL606	3720928	3720939
UN	1637	.	REL606	3725917	3725920
UN	1638	.	REL606	3726574	3726579
UN	1639	.	REL606	3736886	3736886
UN	1640	.	REL606	3738934	3738935
UN	1641	.	REL606	3741955	3742149
UN	1642	.	REL606	3752036	3752039
UN	1643	.	REL606	3753096	3753101
UN	1644	.	REL606	3768193	3768203
UN	1645	.	REL606	3785966	3785968
UN	1646	.	REL606	3785970	3785970
UN	1647	.	REL606	3794640	3794647
UN	1648	.	REL606	3797261	3797261
UN	1649	.	REL606	3799600	3799602
UN	1650	.	REL606	3806050	3806051
UN	1651	.	REL606	3809011	3809016
UN	1652	.	REL606	3814344	3814345
UN	1653	.	REL606	3820910	3820911
UN	1654	.	REL606	3825313	3825313
UN	1655	.	REL606	3827995	3827995
UN	1656	.	REL606	3829558	3829558
UN	1657	.	REL606	3834450	3834450
UN	1658	.	REL606	3834452	3834452
UN	1659	.	REL606	3834879	3834887
UN	1660	.	REL606	3837927	3837929
UN	1661	.	REL606	3842250	3842258
UN	1662	.	REL606	3842581	3842586
UN	1663	.	REL606	3852096	3852100
UN	1664	.	REL606	3852576	3852578
UN	1665	.	REL606	3852580	3852581
UN	1666	.	REL606	3863903	3863907
UN	1667	.	REL606	3868190	3868191
UN	1668	.	REL606	3868894	3868907
UN	1669	.	REL606	3869188	3869197
UN	1670	.	REL606	3876549	3876550
UN	1671	.	REL606	3876552	3876556
UN	1672	.	REL606	3881753	3881759
UN	1673	.	REL606	3884564	3884568
UN	1674	.	REL606	3889897	3889902
UN	1675	.	REL606	3890952	3890954
UN	1676	.	REL606	3891696	3891697
UN	1677	.	REL606	3893931	3893935
UN	1678	.	REL606	3894099	3894100
UN	1679	.	REL606	3894134	3894149
UN	1680	.	REL606	3894197	3894200
UN	1681	.	REL606	3894231	3894238
UN	1682	.	REL606	3894306	3894306
UN	1683	.	REL606	3894451	3894451
UN	1684	.	REL606	3894857	3894865
UN	1685	.	REL606	3894896	3894904
UN	1686	.	REL606	3894997	3901456
UN	1687	.	REL606	3901821	3901822
UN	1688	.	REL606	3903318	3903325
UN	1689	.	REL606	3903327	3903433
UN	1690	.	REL606	3903472	3903486
UN	1691	.	REL606	3903502	3903502
UN	1692	.	REL606	3903505	3903505
UN	1693	.	REL606	3903509	3903509
UN	1694	.	REL606	3903513	3903513
UN	1695	.	REL606	3903515	3903773
UN	1696	.	REL606	3903775	3903775
UN	1697	.	REL606	3903780	3903781
UN	1698	.	REL606	3903783	3903790
UN	1699	.	REL606	3903793	3903793
UN	1700	.	REL606	3903795	3903796
UN	1701	.	REL606	3903799	3903799
UN	1702	.	REL606	3903805	3903834
UN	1703	.	REL606	3903839	3903839
UN	1704	.	REL606	3903842	3903845
UN	1705	.	REL606	3903863	3903901
UN	1706	.	REL606	3903909	3903918
UN	1707	.	REL606	3903923	3903923
UN	1708	.	REL606	3903926	3903931
UN	1709	.	REL606	3903933	3903959
UN	1710	.	REL606	3904005	3904053
UN	1711	.	REL606	3904085	3904087
UN	1712	.	REL606	3904154	3904166
UN	1713	.	REL606	3904209	3904224
UN	1714	.	REL606	3904286	3904286
UN	1715	.	REL606	3904297	3904337
UN	1716	.	REL606	3904441	3904442
UN	1717	.	REL606	3904567	3904567
UN	1718	.	REL606	3904569	3904570
UN	1719	.	REL606	3904720	3904730
UN	1720	.	REL606	3904894	3904903
UN	1721	.	REL606	3904963	3904970
UN	1722	.	REL606	3906785	3906789
UN	1723	.	REL606	3907314	3907315
UN	1724	.	REL606	3907573	3907595
UN	1725	.	REL606	3908163	3908168
UN	1726	.	REL606	3908267	3908281
UN	1727	.	REL606	3908437	3908439
UN	1728	.	REL606	3908489	3908494
UN	1729	.	REL606	3910977	3910977
UN	1730	.	REL606	3910979	3910979
UN	1731	.	REL606	3920268	3920268
UN	1732	.	REL606	3920272	3920277
UN	1733	.	REL606	3926906	3926907
UN	1734	.	REL606	3931134	3931134
UN	1735	.	REL606	3931640	3931642
UN	1736	.	REL606	3934352	3934353
UN	1737	.	REL606	3934355	3934357
UN	1738	.	REL606	3941167	3941168
UN	1739	.	REL606	3941173	3941173
UN	1740	.	REL606	3946123	3946139
UN	1741	.	REL606	3947537	3947542
UN	1742	.	REL606	3948721	3948721
UN	1743	.	REL606	3949674	3949683
UN	1744	.	REL606	3949731	3949769
UN	1745	.	REL606	3950052	3950052
UN	1746	.	REL606	3951427	3951427
UN	1747	.	REL606	3951675	3951696
UN	1748	.	REL606	3954410	3954424
UN	1749	.	REL606	3957253	3957258
UN	1750	.	REL606	3957448	3957453
UN	1751	.	REL606	3957667	3957673
UN	1752	.	REL606	3958492	3958492
UN	1753	.	REL606	3958648	3958658
UN	1754	.	REL606	3959024	3959024
UN	1755	.	REL606	3960936	3960945
UN	1756	.	REL606	3965057	3965085
UN	1757	.	REL606	3965605	3965607
UN	1758	.	REL606	3966324	3966326
UN	1759	.	REL606	3966748	3966748
UN	1760	.	REL606	3966751	3966781
UN	1761	.	REL606	3979130	3979134
UN	1762	.	REL606	3985693	3985698
UN	1763	.	REL606	3992406	3992406
UN	1764	.	REL606	4001216	4001216
UN	1765	.	REL606	4001219	4001220
UN	1766	.	REL606	4006372	4006373
UN	1767	.	REL606	4007536	4007537
UN	1768	.	REL606	4007539	4007539
UN	1769	.	REL606	4013648	4013654
UN	1770	.	REL606	4013755	4013761
UN	1771	.	REL606	4013855	4013855
UN	1772	.	REL606	4014017	4014017
UN	1773	.	REL606	4014019	4014036
UN	1774	.	REL606	4014070	4014070
UN	1775	.	REL606	4014098	4014112
UN	1776	.	REL606	4014171	4014171
UN	1777	.	REL606	4014374	4014376
UN	1778	.	REL606	4014422	4014433
UN	1779	.	REL606	4014446	4014446
UN	1780	.	REL606	4014696	4014706
UN	1781	.	REL606	4014717	4014717
UN	1782	.	REL606	4014721	4014721
UN	1783	.	REL606	4014807	4014808
UN	1784	.	REL606	4015009	4015014
UN	1785	.	REL606	4015016	4015016
UN	1786	.	REL606	4015102	4015121
UN	1787	.	REL606	4015177	4015195
UN	1788	.	REL606	4015435	4015435
UN	1789	.	REL606	4015437	4015437
UN	1790	.	REL606	4015439	4015440
UN	1791	.	REL606	4015442	4015450
UN	1792	.	REL606	4015563	4015569
UN	1793	.	REL606	4015638	4015652
UN	1794	.	REL606	4015966	4015966
UN	1795	.	REL606	4015971	4015986
UN	1796	.	REL606	4015989	4016005
UN	1797	.	REL606	4016016	4016022
UN	1798	.	REL606	4016146	4016167
UN	1799	.	REL606	4016249	4016249
UN	1800	.	REL606	4017746	4017773
UN	1801	.	REL606	4018131	4018131
UN	1802	.	REL606	4018528	4018529
UN	1803	.	REL606	4018544	4018558
UN	1804	.	REL606	4018655	4018678
UN	1805	.	REL606	4018978	4018986
UN	1806	.	REL606	4033085	4033089
UN	1807	.	REL606	4045181	4045182
UN	1808	.	REL606	4046089	4046105
UN	1809	.	REL606	4048760	4048762
UN	1810	.	REL606	4055226	4055228
UN	1811	.	REL606	4056340	4056340
UN	1812	.	REL606	4058287	4058287
UN	1813	.	REL606	4058551	4058552
UN	1814	.	REL606	4060843	4060850
UN	1815	.	REL606	4063061	4063071
UN	1816	.	REL606	4063156	4063156
UN	1817	.	REL606	4063163	4063167
UN	1818	.	REL606	4069717	4069717
UN	1819	.	REL606	4073505	4073512
UN	1820	.	REL606	4083127	4083128
UN	1821	.	REL606	4089827	4089828
UN	1822	.	REL606	4091670	4091680
UN	1823	.	REL606	4094070	4094073
UN	1824	.	REL606	4094413	4094416
UN	1825	.	REL606	4095117	4095137
UN	1826	.	REL606	4100134	4100137
UN	1827	.	REL606	4102222	4102223
UN	1828	.	REL606	4103723	4103723
UN	1829	.	REL606	4106023	4106023
UN	1830	.	REL606	4108226	4108236
UN	1831	.	REL606	4110232	4110238
UN	1832	.	REL606	4110683	4110684
UN	1833	.	REL606	4110722	4110722
UN	1834	.	REL606	4115057	4115059
UN	1835	.	REL606	4123172	4123174
UN	1836	.	REL606	4128916	4128919
UN	1837	.	REL606	4132425	4132426
UN	1838	.	REL606	4132430	4132430
UN	1839	.	REL606	4135209	4135209
UN	1840	.	REL606	4141658	4141670
UN	1841	.	REL606	4146247	4146249
UN	1842	.	REL606	4146371	4146377
UN	1843	.	REL606	4146424	4146436
UN	1844	.	REL606	4146439	4146444
UN	1845	.	REL606	4146446	4146451
UN	1846	.	REL606	4146453	4146456
UN	1847	.	REL606	4146467	4146467
UN	1848	.	REL606	4146469	4146469
UN	1849	.	REL606	4146471	4146471
UN	1850	.	REL606	4146473	4146476
UN	1851	.	REL606	4146479	4146480
UN	1852	.	REL606	4146768	4146782
UN	1853	.	REL606	4146836	4146877
UN	1854	.	REL606	4147059	4147071
UN	1855	.	REL606	4147142	4147142
UN	1856	.	REL606	4147144	4147150
UN	1857	.	REL606	4147226	4147237
UN	1858	.	REL606	4147276	4147312
UN	1859	.	REL606	4147476	4147476
UN	1860	.	REL606	4147609	4147610
UN	1861	.	REL606	4147682	4147726
UN	1862	.	REL606	4147806	4147811
UN	1863	.	REL606	4147874	4147882
UN	1864	.	REL606	4148028	4148030
UN	1865	.	REL606	4148958	4148964
UN	1866	.	REL606	4149705	4149705
UN	1867	.	REL606	4149850	4149853
UN	1868	.	REL606	4149886	4149893
UN	1869	.	REL606	4150225	4150227
UN	1870	.	REL606	4150760	4150761
UN	1871	.	REL606	4150763	4150763
UN	1872	.	REL606	4151199	4151199
UN	1873	.	REL606	4151405	4151410
UN	1874	.	REL606	4161702	4161706
UN	1875	.	REL606	4163018	4163018
UN	1876	.	REL606	4171879	4171881
UN	1877	.	REL606	4173798	4173812
UN	1878	.	REL606	4185707	4185708
UN	1879	.	REL606	4187483	4187495
UN	1880	.	REL606	4187502	4187516
UN	1881	.	REL606	4187556	4187591
UN	1882	.	REL606	4187637	4187650
UN	1883	.	REL606	4187819	4187823
UN	1884	.	REL606	4188010	4188021
UN	1885	.	REL606	4188031	4188031
UN	1886	.	REL606	4188033	4188033
UN	1887	.	REL606	4188071	4188081
UN	1888	.	REL606	4188086	4188086
UN	1889	.	REL606	4188089	4188089
UN	1890	.	REL606	4188091	4188091
UN	1891	.	REL606	4188096	4188096
UN	1892	.	REL606	4188140	4188140
UN	1893	.	REL606	4188147	4188147
UN	1894	.	REL606	4188154	4188154
UN	1895	.	REL606	4188294	4188295
UN	1896	.	REL606	4188328	4188350
UN	1897	.	REL606	4188352	4188365
UN	1898	.	REL606	4188443	4188458
UN	1899	.	REL606	4188490	4188529
UN	1900	.	REL606	4188531	4188533
UN	1901	.	REL606	4188546	4188549
UN	1902	.	REL606	4188552	4188553
UN	1903	.	REL606	4188555	4188555
UN	1904	.	REL606	4188560	4188571
UN	1905	.	REL606	4188637	4188670
UN	1906	.	REL606	4188839	4188839
UN	1907	.	REL606	4188841	4188849
UN	1908	.	REL606	4189082	4189089
UN	1909	.	REL606	4189327	4189343
UN	1910	.	REL606	4189345	4189362
UN	1911	.	REL606	4189684	4189684
UN	1912	.	REL606	4189707	4189712
UN	1913	.	REL606	4189841	4189843
UN	1914	.	REL606	4189877	4189886
UN	1915	.	REL606	4190904	4190908
UN	1916	.	REL606	4190911	4190912
UN	1917	.	REL606	4191600	4191600
UN	1918	.	REL606	4192397	4192402
UN	1919	.	REL606	4192435	4192438
UN	1920	.	REL606	4192621	4192629
UN	1921	.	REL606	4192699	4192723
UN	1922	.	REL606	4192972	4192984
UN	1923	.	REL606	4193025	4193039
UN	1924	.	REL606	4197902	4197935
UN	1925	.	REL606	4198000	4198042
UN	1926	.	REL606	4205160	4205160
UN	1927	.	REL606	4216108	4216116
UN	1928	.	REL606	4216177	4216177
UN	1929	.	REL606	4216513	4216516
UN	1930	.	REL606	4216583	4216592
UN	1931	.	REL606	4226125	4226126
UN	1932	.	REL606	4231485	4231500
UN	1933	.	REL606	4231972	4231980
UN	1934	.	REL606	4232841	4232850
UN	1935	.	REL606	4236676	4236681
UN	1936	.	REL606	4256760	4256761
UN	1937	.	REL606	4256883	4256885
UN	1938	.	REL606	4262253	4262264
UN	1939	.	REL606	4262602	4262605
UN	1940	.	REL606	4262615	4262621
UN	1941	.	REL606	4263007	4263012
UN	1942	.	REL606	4263056	4263061
UN	1943	.	REL606	4265173	4265182
UN	1944	.	REL606	4269615	4269622
UN	1945	.	REL606	4274786	4274980
UN	1946	.	REL606	4274983	4274984
UN	1947	.	REL606	4275016	4275199
UN	1948	.	REL606	4275831	4275838
UN	1949	.	REL606	4276238	4276240
UN	1950	.	REL606	4281586	4281589
UN	1951	.	REL606	4287752	4287753
UN	1952	.	REL606	4288252	4288253
UN	1953	.	REL606	4288676	4288678
UN	1954	.	REL606	4293144	4293145
UN	1955	.	REL606	4296278	4296291
UN	1956	.	REL606	4301039	4301039
UN	1957	.	REL606	4301785	4301791
UN	1958	.	REL606	4303151	4303152
UN	1959	.	REL606	4303656	4303660
UN	1960	.	REL606	4303663	4303664
UN	1961	.	REL606	4303678	4303678
UN	1962	.	REL606	4304660	4304660
UN	1963	.	REL606	4304672	4304745
UN	1964	.	REL606	4304779	4304824
UN	1965	.	REL606	4304882	4304941
UN	1966	.	REL606	4304979	4305025
UN	1967	.	REL606	4311777	4311785
UN	1968	.	REL606	4314764	4314771
UN	1969	.	REL606	4333499	4333504
UN	1970	.	REL606	4334727	4334727
UN	1971	.	REL606	4334730	4334730
UN	1972	.	REL606	4335117	4335117
UN	1973	.	REL606	4336355	4336362
UN	1974	.	REL606	4340301	4340302
UN	1975	.	REL606	4340305	4340305
UN	1976	.	REL606	4341309	4341313
UN	1977	.	REL606	4344178	4344181
UN	1978	.	REL606	4344708	4344709
UN	1979	.	REL606	4345473	4345478
UN	1980	.	REL606	4355421	4355434
UN	1981	.	REL606	4357685	4357689
UN	1982	.	REL606	4368162	4368162
UN	1983	.	REL606	4370546	4370566
UN	1984	.	REL606	4370634	4370681
UN	1985	.	REL606	4370745	4370793
UN	1986	.	REL606	4373053	4373068
UN	1987	.	REL606	4375992	4375992
UN	1988	.	REL606	4378957	4378961
UN	1989	.	REL606	4383081	4383098
UN	1990	.	REL606	4385675	4385676
UN	1991	.	REL606	4387359	4387365
UN	1992	.	REL606	4400797	4400797
UN	1993	.	REL606	4413047	4413049
UN	1994	.	REL606	4414287	4414287
UN	1995	.	REL606	4414497	4414503
UN	1996	.	REL606	4415710	4415715
UN	1997	.	REL606	4419656	4419656
UN	1998	.	REL606	4419658	4419659
UN	1999	.	REL606	4423165	4423165
UN	2000	.	REL606	4427006	4427008
UN	2001	.	REL606	4429589	4429595
UN	2002	.	REL606	4429786	4429787
UN	2003	.	REL606	4430726	4430736
UN	2004	.	REL606	4432005	4432006
UN	2005	.	REL606	4432008	4432012
UN	2006	.	REL606	4432227	4432232
UN	2007	.	REL606	4439326	4439326
UN	2008	.	REL606	4439328	4439328
UN	2009	.	REL606	4440220	4440226
UN	2010	.	REL606	4444557	4444560
UN	2011	.	REL606	4444563	4444563
UN	2012	.	REL606	4445710	4445717
UN	2013	.	REL606	4449594	4449602
UN	2014	.	REL606	4453210	4453217
UN	2015	.	REL606	4467432	4467437
UN	2016	.	REL606	4471774	4471780
UN	2017	.	REL606	4472880	4472887
UN	2018	.	REL606	4475725	4475728
UN	2019	.	REL606	4481667	4481667
UN	2020	.	REL606	4489789	4489798
UN	2021	.	REL606	4494224	4494224
UN	2022	.	REL606	4494359	4494368
UN	2023	.	REL606	4494420	4494420
UN	2024	.	REL606	4502937	4502939
UN	2025	.	REL606	4505173	4505173
UN	2026	.	REL606	4507499	4507501
UN	2027	.	REL606	4507890	4507894
UN	2028	.	REL606	4510382	4510383
UN	2029	.	REL606	4520636	4520636
UN	2030	.	REL606	4521814	4521814
UN	2031	.	REL606	4521851	4521855
UN	2032	.	REL606	4522277	4561282
UN	2033	.	REL606	4566289	4566290
UN	2034	.	REL606	4568567	4568567
UN	2035	.	REL606	4573169	4573172
UN	2036	.	REL606	4574051	4574055
UN	2037	.	REL606	4574851	4574852
UN	2038	.	REL606	4578947	4578948
UN	2039	.	REL606	4585660	4585660
UN	2040	.	REL606	4588671	4588671
UN	2041	.	REL606	4589273	4589274
UN	2042	.	REL606	4595342	4595371
UN	2043	.	REL606	4595580	4595606
UN	2044	.	REL606	4603520	4603528
UN	2045	.	REL606	4603588	4603629
UN	2046	.	REL606	4607334	4607335
UN	2047	.	REL606	4610900	4610909
UN	2048	.	REL606	4612517	4612518
UN	2049	.	REL606	4622409	4622412
UN	2050	.	REL606	4629471	4629472
DP	2051	.	REL606	1	1	REL606	4629812	-1	background_e_value=0.000e+00	candidate_discordant_count=4028	concordant_count=0.0	discordant_count=2364	distinct_discordant_count=856	expected_concordant_count=2420.3	frequency=1.0000	frequency_lower=0.9965	frequency_upper=1.0000	ignore=CIRCULAR_CHROMOSOME	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.35	side_1_annotate_key=gene	side_1_concordant_count=0	side_1_coverage=0.00	side_1_discordant_count=2364	side_1_gene_name=–/thrL	side_1_gene_position=intergenic (–/-189)	side_1_gene_product=–/thr operon leader peptide	side_1_gene_strand=–/>	side_1_locus_tag=–/ECB_00001	side_1_unpaired_count=633	side_2_annotate_key=gene	side_2_concordant_count=0	side_2_coverage=0.00	side_2_discordant_count=2364	side_2_gene_name=lasT/–	side_2_gene_position=intergenic (+24/–)	side_2_gene_product=predicted rRNA methyltransferase/–	side_2_gene_strand=>/–	side_2_locus_tag=ECB_04279/–	side_2_unpaired_count=619
DP	2052	.	REL606	1778	1	REL606	1616868	1	background_e_value=0.000e+00	candidate_discordant_count=894	concordant_count=1490.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0007	frequency_lower=0.0000	frequency_upper=0.0032	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1572	side_1_coverage=0.65	side_1_discordant_count=1	side_1_gene_name=thrA	side_1_gene_position=coding (1443/2463 nt)	side_1_gene_product=bifunctional aspartokinase I/homeserine dehydrogenase I	side_1_gene_strand=>	side_1_locus_tag=ECB_00002	side_1_unpaired_count=651	side_2_annotate_key=gene	side_2_concordant_count=1409	side_2_coverage=0.58	side_2_discordant_count=1	side_2_gene_name=ECB_01526	side_2_gene_position=coding (8/150 nt)	side_2_gene_product=putative pathogenicity island protein (fragment)	side_2_gene_strand=<	side_2_locus_tag=ECB_01526	side_2_unpaired_count=813
DP	2053	.	REL606	10972	1	REL606	2085167	-1	background_e_value=4.007e-300	candidate_discordant_count=179	concordant_count=2062.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2877	side_1_coverage=1.19	side_1_discordant_count=1	side_1_unpaired_count=1091	side_2_annotate_key=gene	side_2_concordant_count=1248	side_2_coverage=0.52	side_2_discordant_count=1	side_2_unpaired_count=1045
DP	2054	.	REL606	84475	-1	REL606	163294	1	background_e_value=9.800e+01	candidate_discordant_count=15	concordant_count=2444.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2513	side_1_coverage=1.04	side_1_discordant_count=2	side_1_unpaired_count=611	side_2_annotate_key=gene	side_2_concordant_count=2376	side_2_coverage=0.98	side_2_discordant_count=2	side_2_unpaired_count=534
DP	2055	.	REL606	167957	-1	REL606	211733	1	background_e_value=7.500e+01	candidate_discordant_count=12	concordant_count=2554.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2363	side_1_coverage=0.98	side_1_discordant_count=1	side_1_unpaired_count=527	side_2_annotate_key=gene	side_2_concordant_count=2746	side_2_coverage=1.13	side_2_discordant_count=1	side_2_unpaired_count=522
DP	2056	.	REL606	207848	-1	REL606	577663	1	background_e_value=1.230e+02	candidate_discordant_count=20	concordant_count=2197.0	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2197	side_1_coverage=0.91	side_1_discordant_count=3	side_1_unpaired_count=549	side_2_annotate_key=repeat	side_2_concordant_count=2238	side_2_coverage=NA	side_2_discordant_count=3	side_2_redundant=1	side_2_unpaired_count=458
DP	2057	.	REL606	225124	-1	REL606	343505	1	background_e_value=9.300e+01	candidate_discordant_count=11	concordant_count=1924.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0025	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2057	side_1_coverage=0.85	side_1_discordant_count=1	side_1_unpaired_count=529	side_2_annotate_key=gene	side_2_concordant_count=1792	side_2_coverage=0.74	side_2_discordant_count=1	side_2_unpaired_count=525
DP	2058	.	REL606	227359	1	REL606	231786	-1	background_e_value=9.232e-77	candidate_discordant_count=63	concordant_count=2428.0	discordant_count=371	distinct_discordant_count=146	expected_concordant_count=2420.3	frequency=0.0567	frequency_lower=0.0494	frequency_upper=0.0648	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.06	reject=DISCORDANT_PAIR_FREQUENCY	side_1_annotate_key=gene	side_1_concordant_count=1792	side_1_coverage=0.74	side_1_discordant_count=378	side_1_gene_name=rrsH	side_1_gene_position=noncoding (751/1542 nt)	side_1_gene_product=16S ribosomal RNA	side_1_gene_strand=>	side_1_locus_tag=ECB_r00001	side_1_unpaired_count=14237	side_2_annotate_key=gene	side_2_concordant_count=3064	side_2_coverage=1.27	side_2_discordant_count=461	side_2_gene_name=rrfH	side_2_gene_position=noncoding (107/120 nt)	side_2_gene_product=5S ribosomal RNA	side_2_gene_strand=>	side_2_locus_tag=ECB_r00003	side_2_unpaired_count=15505
DP	2059	.	REL606	235874	-1	REL606	262366	1	background_e_value=1.230e+02	candidate_discordant_count=21	concordant_count=2683.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2826	side_1_coverage=1.17	side_1_discordant_count=1	side_1_unpaired_count=1608	side_2_annotate_key=gene	side_2_concordant_count=2541	side_2_coverage=1.05	side_2_discordant_count=1	side_2_unpaired_count=4610
DP	2060	.	REL606	257441	-1	REL606	280266	1	background_e_value=2.090e+02	candidate_discordant_count=29	concordant_count=2491.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2589	side_1_coverage=1.07	side_1_discordant_count=2	side_1_unpaired_count=619	side_2_annotate_key=gene	side_2_concordant_count=2393	side_2_coverage=0.99	side_2_discordant_count=2	side_2_unpaired_count=654
DP	2061	.	REL606	261762	-1	REL606	362969	1	background_e_value=9.600e+01	candidate_discordant_count=13	concordant_count=2869.0	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2563	side_1_coverage=1.06	side_1_discordant_count=5	side_1_unpaired_count=622	side_2_annotate_key=gene	side_2_concordant_count=3175	side_2_coverage=1.31	side_2_discordant_count=5	side_2_unpaired_count=558
DP	2062	.	REL606	315502	-1	REL606	402802	1	background_e_value=1.220e+02	candidate_discordant_count=34	concordant_count=2383.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2404	side_1_coverage=0.99	side_1_discordant_count=1	side_1_unpaired_count=863	side_2_annotate_key=gene	side_2_concordant_count=2362	side_2_coverage=0.98	side_2_discordant_count=1	side_2_unpaired_count=583
DP	2063	.	REL606	331767	-1	REL606	356568	1	background_e_value=1.220e+02	candidate_discordant_count=21	concordant_count=2612.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2824	side_1_coverage=1.17	side_1_discordant_count=1	side_1_unpaired_count=832	side_2_annotate_key=gene	side_2_concordant_count=2401	side_2_coverage=0.99	side_2_discordant_count=1	side_2_unpaired_count=563
DP	2064	.	REL606	340987	-1	REL606	431261	1	background_e_value=1.300e+02	candidate_discordant_count=33	concordant_count=2042.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2067	side_1_coverage=0.85	side_1_discordant_count=4	side_1_unpaired_count=445	side_2_annotate_key=gene	side_2_concordant_count=2017	side_2_coverage=0.83	side_2_discordant_count=4	side_2_unpaired_count=527
DP	2065	.	REL606	397379	-1	REL606	447071	1	background_e_value=1.320e+02	candidate_discordant_count=12	concordant_count=2532.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2715	side_1_coverage=1.12	side_1_discordant_count=1	side_1_unpaired_count=579	side_2_annotate_key=gene	side_2_concordant_count=2349	side_2_coverage=0.97	side_2_discordant_count=1	side_2_unpaired_count=543
DP	2066	.	REL606	398418	-1	REL606	471047	1	background_e_value=1.280e+02	candidate_discordant_count=17	concordant_count=2567.5	discordant_count=7	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2911	side_1_coverage=1.20	side_1_discordant_count=7	side_1_unpaired_count=533	side_2_annotate_key=gene	side_2_concordant_count=2224	side_2_coverage=0.92	side_2_discordant_count=7	side_2_unpaired_count=544
DP	2067	.	REL606	406242	-1	REL606	679663	1	background_e_value=1.170e+02	candidate_discordant_count=22	concordant_count=2346.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2314	side_1_coverage=0.96	side_1_discordant_count=2	side_1_unpaired_count=590	side_2_annotate_key=gene	side_2_concordant_count=2379	side_2_coverage=0.98	side_2_discordant_count=2	side_2_unpaired_count=799
DP	2068	.	REL606	416246	-1	REL606	526041	1	background_e_value=1.080e+02	candidate_discordant_count=20	concordant_count=2683.5	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3075	side_1_coverage=1.27	side_1_discordant_count=6	side_1_unpaired_count=531	side_2_annotate_key=gene	side_2_concordant_count=2292	side_2_coverage=0.95	side_2_discordant_count=6	side_2_unpaired_count=470
DP	2069	.	REL606	448191	-1	REL606	454741	1	background_e_value=3.420e+02	candidate_discordant_count=23	concordant_count=2552.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2466	side_1_coverage=1.02	side_1_discordant_count=2	side_1_unpaired_count=509	side_2_annotate_key=gene	side_2_concordant_count=2638	side_2_coverage=1.09	side_2_discordant_count=2	side_2_unpaired_count=524
DP	2070	.	REL606	456769	-1	REL606	481989	1	background_e_value=9.600e+01	candidate_discordant_count=19	concordant_count=2321.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2315	side_1_coverage=0.96	side_1_discordant_count=3	side_1_unpaired_count=525	side_2_annotate_key=gene	side_2_concordant_count=2328	side_2_coverage=0.96	side_2_discordant_count=3	side_2_unpaired_count=687
DP	2071	.	REL606	514501	-1	REL606	652236	1	background_e_value=8.200e+01	candidate_discordant_count=19	concordant_count=2535.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2361	side_1_coverage=0.98	side_1_discordant_count=1	side_1_unpaired_count=577	side_2_annotate_key=gene	side_2_concordant_count=2710	side_2_coverage=1.12	side_2_discordant_count=1	side_2_unpaired_count=679
PD	2072	.	REL606	545657	-1	REL606	545658	1	ambiguous_pair_count=489	candidate_covering_count=1990	censoring_corrected_z_score=-35.19	distinct_pair_count=244	frequency=0.5975	frequency_lower=0.5742	frequency_upper=0.6204	normal_pair_count=506	position_range=286	repeat_name=IS1	repeat_name_evidence=size	repeat_size_candidates=IS1	repeat_size_difference=25	score=31.0	seed_z_score=-34.58	shifted_pair_count=751	side_1_annotate_key=gene	side_1_gene_name=ylcG	side_1_gene_position=coding (38/141 nt)	side_1_gene_product=predicted protein	side_1_gene_strand=>	side_1_locus_tag=ECB_00501	side_2_annotate_key=gene	side_2_gene_name=ylcG	side_2_gene_position=coding (39/141 nt)	side_2_gene_product=predicted protein	side_2_gene_strand=>	side_2_locus_tag=ECB_00501	size_shift=-793	size_shift_lower=-796	size_shift_upper=-787	total_pair_count=1746
DP	2073	.	REL606	546191	1	REL606	3024683	1	background_e_value=1.334e-02	candidate_discordant_count=9	concordant_count=1151.0	discordant_count=9	distinct_discordant_count=3	expected_concordant_count=2420.3	frequency=0.0026	frequency_lower=0.0007	frequency_upper=0.0067	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2297	side_1_coverage=0.95	side_1_discordant_count=9	side_1_gene_name=ybcQ	side_1_gene_position=coding (346/384 nt)	side_1_gene_product=predicted antitermination protein	side_1_gene_strand=>	side_1_locus_tag=ECB_00502	side_1_unpaired_count=4800	side_2_annotate_key=gene	side_2_concordant_count=5	side_2_coverage=0.00	side_2_discordant_count=9	side_2_gene_name=IS1	side_2_gene_position=noncoding (30/768 nt)	side_2_gene_product=repeat region	side_2_gene_strand=<	side_2_unpaired_count=122
PD	2074	.	REL606	547480	-1	REL606	549817	1	ambiguous_pair_count=0	candidate_covering_count=1094	censoring_corrected_z_score=56.83	distinct_pair_count=417	frequency=0.9982	frequency_lower=0.9943	frequency_upper=0.9997	normal_pair_count=2	position_range=1072	score=87.4	seed_z_score=56.84	shifted_pair_count=1093	side_1_annotate_key=gene	side_1_gene_name=IS1	side_1_gene_position=noncoding (220/768 nt)	side_1_gene_product=repeat region	side_1_gene_strand=<	side_2_annotate_key=gene	side_2_gene_name=ybcT	side_2_gene_position=coding (242/462 nt)	side_2_gene_product=predicted murein endopeptidase	side_2_gene_strand=>	side_2_locus_tag=ECB_00508	size_shift=2336	size_shift_lower=2334	size_shift_upper=2337	total_pair_count=1095
DP	2075	.	REL606	553041	1	REL606	557395	-1	background_e_value=1.370e-34	candidate_discordant_count=514	concordant_count=2582.5	discordant_count=86	distinct_discordant_count=37	expected_concordant_count=2420.3	frequency=0.0141	frequency_lower=0.0106	frequency_upper=0.0185	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.02	reject=DISCORDANT_PAIR_FREQUENCY	side_1_annotate_key=gene	side_1_concordant_count=1838	side_1_coverage=0.76	side_1_discordant_count=96	side_1_gene_name=ECB_00512	side_1_gene_position=coding (1201/2817 nt)	side_1_gene_product=putative tail component of prophage	side_1_gene_strand=>	side_1_locus_tag=ECB_00512	side_1_unpaired_count=1356	side_2_annotate_key=gene	side_2_concordant_count=3327	side_2_coverage=1.37	side_2_discordant_count=101	side_2_gene_name=ECB_00515	side_2_gene_position=coding (47/705 nt)	side_2_gene_product=conserved hypothetical protein	side_2_gene_strand=>	side_2_locus_tag=ECB_00515	side_2_unpaired_count=1458
DP	2076	.	REL606	553355	1	REL606	1615474	1	background_e_value=0.000e+00	candidate_discordant_count=5212	concordant_count=1872.0	discordant_count=1051	distinct_discordant_count=363	expected_concordant_count=2420.3	frequency=0.1624	frequency_lower=0.1497	frequency_upper=0.1758	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.15	side_1_annotate_key=gene	side_1_concordant_count=1872	side_1_coverage=0.77	side_1_discordant_count=1051	side_1_gene_name=ECB_00512	side_1_gene_position=coding (1515/2817 nt)	side_1_gene_product=putative tail component of prophage	side_1_gene_strand=>	side_1_locus_tag=ECB_00512	side_1_unpaired_count=1360	side_2_annotate_key=repeat	side_2_concordant_count=0	side_2_coverage=NA	side_2_discordant_count=1051	side_2_gene_name=IS3	side_2_gene_position=noncoding (1/1255 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	side_2_redundant=1	side_2_unpaired_count=2206
DP	2077	.	REL606	554305	1	REL606	1504539	1	background_e_value=0.000e+00	candidate_discordant_count=500	concordant_count=2399.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2278	side_1_coverage=0.94	side_1_discordant_count=1	side_1_unpaired_count=1368	side_2_annotate_key=gene	side_2_concordant_count=2520	side_2_coverage=1.04	side_2_discordant_count=1	side_2_unpaired_count=1360
DP	2078	.	REL606	573346	-1	REL606	632326	1	background_e_value=1.230e+02	candidate_discordant_count=25	concordant_count=2190.5	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2096	side_1_coverage=0.87	side_1_discordant_count=6	side_1_unpaired_count=927	side_2_annotate_key=gene	side_2_concordant_count=2285	side_2_coverage=0.94	side_2_discordant_count=6	side_2_unpaired_count=4795
DP	2079	.	REL606	577988	-1	REL606	783657	1	background_e_value=1.070e+02	candidate_discordant_count=9	concordant_count=2398.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2062	side_1_coverage=0.85	side_1_discordant_count=2	side_1_unpaired_count=563	side_2_annotate_key=gene	side_2_concordant_count=2734	side_2_coverage=1.13	side_2_discordant_count=2	side_2_unpaired_count=592
DP	2080	.	REL606	578016	-1	REL606	592652	1	background_e_value=2.350e+02	candidate_discordant_count=241	concordant_count=2037.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2037	side_1_coverage=0.84	side_1_discordant_count=9	side_1_unpaired_count=563	side_2_annotate_key=repeat	side_2_concordant_count=2829	side_2_coverage=NA	side_2_discordant_count=2	side_2_redundant=1	side_2_unpaired_count=757
DP	2081	.	REL606	588803	-1	REL606	599868	1	background_e_value=7.469e-03	candidate_discordant_count=20	concordant_count=2719.0	discordant_count=4	distinct_discordant_count=4	expected_concordant_count=2420.3	frequency=0.0015	frequency_lower=0.0005	frequency_upper=0.0034	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2956	side_1_coverage=1.22	side_1_discordant_count=4	side_1_gene_name=IS150	side_1_gene_position=noncoding (309/1977 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_unpaired_count=7542	side_2_annotate_key=gene	side_2_concordant_count=2482	side_2_coverage=1.03	side_2_discordant_count=4	side_2_gene_name=entF	side_2_gene_position=coding (3004/3882 nt)	side_2_gene_product=enterobactin synthase multienzyme complex component, ATP-dependent	side_2_gene_strand=>	side_2_locus_tag=ECB_00553	side_2_unpaired_count=512
PD	2082	.	REL606	643366	-1	REL606	643367	1	ambiguous_pair_count=36	candidate_covering_count=1402	distinct_pair_count=478	frequency=0.9824	frequency_lower=0.9754	frequency_upper=0.9879	normal_pair_count=24	position_range=3	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=71	score=113.0	seed_z_score=-64.28	shifted_pair_count=1342	side_1_annotate_key=gene	side_1_gene_name=ybeF	side_1_gene_position=coding (596/954 nt)	side_1_gene_product=predicted DNA-binding transcriptional regulator	side_1_gene_strand=<	side_1_locus_tag=ECB_00598	side_2_annotate_key=gene	side_2_gene_name=ybeF	side_2_gene_position=coding (595/954 nt)	side_2_gene_product=predicted DNA-binding transcriptional regulator	side_2_gene_strand=<	side_2_locus_tag=ECB_00598	size_shift=-1514	size_shift_lower=-1517	size_shift_upper=-1506	total_pair_count=1402
DP	2083	.	REL606	652631	-1	REL606	662134	1	background_e_value=1.281e+03	candidate_discordant_count=2314	concordant_count=2887.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0016	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2887	side_1_coverage=1.19	side_1_discordant_count=2	side_1_unpaired_count=515	side_2_annotate_key=repeat	side_2_concordant_count=2580	side_2_coverage=NA	side_2_discordant_count=2	side_2_redundant=1	side_2_unpaired_count=8706
DP	2084	.	REL606	664959	-1	REL606	729164	1	background_e_value=1.150e+02	candidate_discordant_count=23	concordant_count=2533.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2254	side_1_coverage=0.93	side_1_discordant_count=1	side_1_unpaired_count=2285	side_2_annotate_key=gene	side_2_concordant_count=2813	side_2_coverage=1.16	side_2_discordant_count=1	side_2_unpaired_count=669
DP	2085	.	REL606	665290	1	REL606	3901457	1	background_e_value=1.317e-11	candidate_discordant_count=18	concordant_count=1203.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0008	frequency_lower=0.0000	frequency_upper=0.0039	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2407	side_1_coverage=0.99	side_1_discordant_count=4	side_1_gene_name=IS150	side_1_gene_position=noncoding (603/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_1_unpaired_count=4884	side_2_annotate_key=gene	side_2_concordant_count=0	side_2_coverage=0.00	side_2_discordant_count=6	side_2_gene_name=yieO	side_2_gene_position=coding (963/1428 nt)	side_2_gene_product=predicted multidrug or homocysteine efflux system	side_2_gene_strand=<	side_2_locus_tag=ECB_03640	side_2_unpaired_count=7287
DP	2086	.	REL606	665756	-1	REL606	708559	1	background_e_value=1.180e+02	candidate_discordant_count=21	concordant_count=2297.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2533	side_1_coverage=1.05	side_1_discordant_count=1	side_1_unpaired_count=8079	side_2_annotate_key=gene	side_2_concordant_count=2062	side_2_coverage=0.85	side_2_discordant_count=1	side_2_unpaired_count=1446
DP	2087	.	REL606	684295	-1	REL606	713150	1	background_e_value=1.590e+02	candidate_discordant_count=44	concordant_count=2934.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0016	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2934	side_1_coverage=1.21	side_1_discordant_count=1	side_1_unpaired_count=1042	side_2_annotate_key=repeat	side_2_concordant_count=1750	side_2_coverage=NA	side_2_discordant_count=1	side_2_redundant=1	side_2_unpaired_count=2772
DP	2088	.	REL606	714398	-1	REL606	880741	1	background_e_value=1.410e+02	candidate_discordant_count=20	concordant_count=2505.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1888	side_1_coverage=0.78	side_1_discordant_count=1	side_1_unpaired_count=2002	side_2_annotate_key=gene	side_2_concordant_count=3123	side_2_coverage=1.29	side_2_discordant_count=1	side_2_unpaired_count=599
DP	2089	.	REL606	799492	-1	REL606	834435	1	background_e_value=1.110e+02	candidate_discordant_count=64	concordant_count=2657.5	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3151	side_1_coverage=1.30	side_1_discordant_count=5	side_1_unpaired_count=676	side_2_annotate_key=gene	side_2_concordant_count=2164	side_2_coverage=0.89	side_2_discordant_count=5	side_2_unpaired_count=540
DP	2090	.	REL606	800816	-1	REL606	1196654	1	background_e_value=7.500e+01	candidate_discordant_count=40	concordant_count=2747.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2780	side_1_coverage=1.15	side_1_discordant_count=4	side_1_unpaired_count=716	side_2_annotate_key=gene	side_2_concordant_count=2715	side_2_coverage=1.12	side_2_discordant_count=4	side_2_unpaired_count=640
DP	2091	.	REL606	805029	-1	REL606	822161	1	background_e_value=1.010e+02	candidate_discordant_count=31	concordant_count=2167.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2375	side_1_coverage=0.98	side_1_discordant_count=4	side_1_unpaired_count=600	side_2_annotate_key=gene	side_2_concordant_count=1959	side_2_coverage=0.81	side_2_discordant_count=4	side_2_unpaired_count=457
DP	2092	.	REL606	868478	-1	REL606	990174	1	background_e_value=1.306e+01	candidate_discordant_count=15	concordant_count=2762.5	discordant_count=2	distinct_discordant_count=2	expected_concordant_count=2420.3	frequency=0.0007	frequency_lower=0.0001	frequency_upper=0.0023	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2950	side_1_coverage=1.22	side_1_discordant_count=2	side_1_gene_name=yliF	side_1_gene_position=coding (592/1329 nt)	side_1_gene_product=predicted diguanylate cyclase	side_1_gene_strand=>	side_1_locus_tag=ECB_00801	side_1_unpaired_count=549	side_2_annotate_key=gene	side_2_concordant_count=2575	side_2_coverage=1.06	side_2_discordant_count=2	side_2_gene_name=ycbC	side_2_gene_position=coding (320/780 nt)	side_2_gene_product=conserved inner membrane protein	side_2_gene_strand=<	side_2_locus_tag=ECB_00924	side_2_unpaired_count=514
DP	2093	.	REL606	879764	-1	REL606	906499	1	background_e_value=1.220e+02	candidate_discordant_count=63	concordant_count=2782.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2872	side_1_coverage=1.19	side_1_discordant_count=2	side_1_unpaired_count=670	side_2_annotate_key=gene	side_2_concordant_count=2693	side_2_coverage=1.11	side_2_discordant_count=1	side_2_unpaired_count=652
DP	2094	.	REL606	941320	-1	REL606	952233	1	background_e_value=7.400e+01	candidate_discordant_count=68	concordant_count=2329.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2457	side_1_coverage=1.02	side_1_discordant_count=3	side_1_unpaired_count=903	side_2_annotate_key=gene	side_2_concordant_count=2202	side_2_coverage=0.91	side_2_discordant_count=3	side_2_unpaired_count=670
DP	2095	.	REL606	954157	-1	REL606	1162935	1	background_e_value=9.300e+01	candidate_discordant_count=15	concordant_count=2371.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2259	side_1_coverage=0.93	side_1_discordant_count=3	side_1_unpaired_count=424	side_2_annotate_key=gene	side_2_concordant_count=2484	side_2_coverage=1.03	side_2_discordant_count=3	side_2_unpaired_count=549
DP	2096	.	REL606	963554	-1	REL606	1014753	1	background_e_value=1.120e+02	candidate_discordant_count=45	concordant_count=2417.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2548	side_1_coverage=1.05	side_1_discordant_count=3	side_1_unpaired_count=691	side_2_annotate_key=gene	side_2_concordant_count=2287	side_2_coverage=0.94	side_2_discordant_count=3	side_2_unpaired_count=569
PD	2097	.	REL606	1047827	-1	REL606	1047828	1	ambiguous_pair_count=53	candidate_covering_count=1112	distinct_pair_count=385	frequency=0.9802	frequency_lower=0.9716	frequency_upper=0.9867	normal_pair_count=21	position_range=15	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-14	score=87.8	seed_z_score=-56.95	shifted_pair_count=1038	side_1_annotate_key=gene	side_1_gene_name=yccK/yccA	side_1_gene_position=intergenic (-68/+23)	side_1_gene_product=predicted sulfite reductase subunit/inner membrane protein	side_1_gene_strand=</<	side_1_locus_tag=ECB_00973/ECB_00974	side_2_annotate_key=gene	side_2_gene_name=yccK/yccA	side_2_gene_position=intergenic (-69/+22)	side_2_gene_product=predicted sulfite reductase subunit/inner membrane protein	side_2_gene_strand=</<	side_2_locus_tag=ECB_00973/ECB_00974	size_shift=-1429	size_shift_lower=-1432	size_shift_upper=-1421	total_pair_count=1112
DP	2098	.	REL606	1213486	-1	REL606	1270947	1	background_e_value=1.010e+02	candidate_discordant_count=71	concordant_count=1771.5	discordant_count=7	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0027	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2933	side_1_coverage=1.21	side_1_discordant_count=7	side_1_gene_name=ycgX/ycgE	side_1_gene_position=intergenic (-218/+3)	side_1_gene_product=hypothetical protein/predicted DNA-binding transcriptional regulator	side_1_gene_strand=</<	side_1_locus_tag=ECB_01136/ECB_01137	side_1_unpaired_count=701	side_2_annotate_key=gene	side_2_concordant_count=610	side_2_coverage=0.25	side_2_discordant_count=7	side_2_gene_name=chaA	side_2_gene_position=coding (1052/1101 nt)	side_2_gene_product=calcium/sodium:proton antiporter	side_2_gene_strand=<	side_2_locus_tag=ECB_01194	side_2_unpaired_count=1017
DP	2099	.	REL606	1248578	-1	REL606	1286806	1	background_e_value=1.480e+02	candidate_discordant_count=121	concordant_count=2578.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2629	side_1_coverage=1.09	side_1_discordant_count=1	side_1_unpaired_count=657	side_2_annotate_key=gene	side_2_concordant_count=2528	side_2_coverage=1.04	side_2_discordant_count=1	side_2_unpaired_count=748
PD	2100	.	REL606	1270361	-1	REL606	1270362	1	ambiguous_pair_count=192	candidate_covering_count=638	censoring_corrected_z_score=-38.63	distinct_pair_count=146	frequency=0.9081	frequency_lower=0.8824	frequency_upper=0.9296	normal_pair_count=41	position_range=612	score=38.2	seed_z_score=-38.03	shifted_pair_count=405	side_1_annotate_key=gene	side_1_gene_name=ldrB/ldrC	side_1_gene_position=intergenic (-403/+25)	side_1_gene_product=toxic polypeptide, small/toxic polypeptide, small	side_1_gene_strand=</<	side_1_locus_tag=ECB_01192/ECB_01193	side_2_annotate_key=gene	side_2_gene_name=ldrB/ldrC	side_2_gene_position=intergenic (-404/+24)	side_2_gene_product=toxic polypeptide, small/toxic polypeptide, small	side_2_gene_strand=</<	side_2_locus_tag=ECB_01192/ECB_01193	size_shift=-850	size_shift_lower=-867	size_shift_upper=-840	total_pair_count=638
DP	2101	.	REL606	1273666	-1	REL606	1317473	1	background_e_value=1.280e+03	candidate_discordant_count=41	concordant_count=2572.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2953	side_1_coverage=1.22	side_1_discordant_count=1	side_1_unpaired_count=1096	side_2_annotate_key=gene	side_2_concordant_count=2192	side_2_coverage=0.91	side_2_discordant_count=1	side_2_unpaired_count=1192
DP	2102	.	REL606	1316516	-1	REL606	3902257	-1	background_e_value=2.736e-06	candidate_discordant_count=13	concordant_count=1467.0	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0007	frequency_lower=0.0000	frequency_upper=0.0032	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2151	side_1_coverage=0.89	side_1_discordant_count=6	side_1_gene_name=trpC	side_1_gene_position=coding (864/1359 nt)	side_1_gene_product=bifunctional indole-3-glycerol phosphate synthase/phosphoribosylanthranilate isomerase	side_1_gene_strand=<	side_1_locus_tag=ECB_01236	side_1_unpaired_count=565	side_2_annotate_key=gene	side_2_concordant_count=783	side_2_coverage=0.32	side_2_discordant_count=6	side_2_gene_name=yieO	side_2_gene_position=coding (163/1428 nt)	side_2_gene_product=predicted multidrug or homocysteine efflux system	side_2_gene_strand=<	side_2_locus_tag=ECB_03640	side_2_unpaired_count=156
PD	2103	.	REL606	1420708	-1	REL606	1420709	1	ambiguous_pair_count=102	candidate_covering_count=1124	censoring_corrected_z_score=-56.72	distinct_pair_count=350	frequency=0.9706	frequency_lower=0.9604	frequency_upper=0.9788	normal_pair_count=30	position_range=4	repeat_name=IS3	repeat_name_evidence=junction	repeat_size_difference=52	score=87.1	seed_z_score=-56.74	shifted_pair_count=992	side_1_annotate_key=gene	side_1_gene_name=ynaK/ECB_01341	side_1_gene_position=intergenic (+20/-13)	side_1_gene_product=conserved protein/hypothetical protein	side_1_gene_strand=>/>	side_1_locus_tag=ECB_01340/ECB_01341	side_2_annotate_key=gene	side_2_gene_name=ynaK/ECB_01341	side_2_gene_position=intergenic (+21/-12)	side_2_gene_product=conserved protein/hypothetical protein	side_2_gene_strand=>/>	side_2_locus_tag=ECB_01340/ECB_01341	size_shift=-1307	size_shift_lower=-1310	size_shift_upper=-1297	total_pair_count=1124
PD	2104	.	REL606	1428810	-1	REL606	1428811	1	ambiguous_pair_count=680	candidate_covering_count=2234	censoring_corrected_z_score=-65.42	distinct_pair_count=508	frequency=0.9022	frequency_lower=0.8889	frequency_upper=0.9143	normal_pair_count=152	position_range=23	repeat_name=IS1	repeat_name_evidence=junction	repeat_size_difference=-41	score=117.2	seed_z_score=-66.81	shifted_pair_count=1402	side_1_annotate_key=gene	side_1_gene_name=ompN/ydbK	side_1_gene_position=intergenic (-311/+56)	side_1_gene_product=outer membrane pore protein N, non-specific/fused predicted pyruvate-flavodoxin oxidoreductase: conserved protein/conserved protein/FeS binding protein	side_1_gene_strand=</<	side_1_locus_tag=ECB_01348/ECB_01349	side_2_annotate_key=gene	side_2_gene_name=ompN/ydbK	side_2_gene_position=intergenic (-312/+55)	side_2_gene_product=outer membrane pore protein N, non-specific/fused predicted pyruvate-flavodoxin oxidoreductase: conserved protein/conserved protein/FeS binding protein	side_2_gene_strand=</<	side_2_locus_tag=ECB_01348/ECB_01349	size_shift=-727	size_shift_lower=-735	size_shift_upper=-726	total_pair_count=2234
PD	2105	.	REL606	1451971	-1	REL606	1451972	1	ambiguous_pair_count=48	candidate_covering_count=1177	distinct_pair_count=386	frequency=0.9486	frequency_lower=0.9365	frequency_upper=0.9590	normal_pair_count=58	position_range=14	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=61	score=92.8	seed_z_score=-58.49	shifted_pair_count=1071	side_1_annotate_key=gene	side_1_gene_name=acpD	side_1_gene_position=coding (221/606 nt)	side_1_gene_product=acyl carrier protein phosphodiesterase	side_1_gene_strand=<	side_1_locus_tag=ECB_01367	side_2_annotate_key=gene	side_2_gene_name=acpD	side_2_gene_position=coding (220/606 nt)	side_2_gene_product=acyl carrier protein phosphodiesterase	side_2_gene_strand=<	side_2_locus_tag=ECB_01367	size_shift=-1504	size_shift_lower=-1509	size_shift_upper=-1499	total_pair_count=1177
PD	2106	.	REL606	1462295	-1	REL606	1462296	1	ambiguous_pair_count=35	candidate_covering_count=1289	censoring_corrected_z_score=-61.06	distinct_pair_count=446	frequency=0.9761	frequency_lower=0.9677	frequency_upper=0.9827	normal_pair_count=30	position_range=96	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-38	score=101.6	seed_z_score=-61.11	shifted_pair_count=1224	side_1_annotate_key=gene	side_1_gene_name=mokB/trg	side_1_gene_position=intergenic (-57/-284)	side_1_gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	side_1_gene_strand=</>	side_1_locus_tag=ECB_01377/ECB_01378	side_2_annotate_key=gene	side_2_gene_name=mokB/trg	side_2_gene_position=intergenic (-58/-283)	side_2_gene_product=regulatory peptide/methyl-accepting chemotaxis protein III, ribose and galactose sensor receptor	side_2_gene_strand=</>	side_2_locus_tag=ECB_01377/ECB_01378	size_shift=-1405	size_shift_lower=-1406	size_shift_upper=-1397	total_pair_count=1289
DP	2107	.	REL606	1462529	-1	REL606	2060690	1	background_e_value=1.240e+02	candidate_discordant_count=164	concordant_count=1925.0	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0025	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1448	side_1_coverage=0.60	side_1_discordant_count=6	side_1_unpaired_count=5159	side_2_annotate_key=gene	side_2_concordant_count=2402	side_2_coverage=0.99	side_2_discordant_count=6	side_2_unpaired_count=633
DP	2108	.	REL606	1497168	-1	REL606	2682027	1	background_e_value=4.500e+01	candidate_discordant_count=1873	concordant_count=2951.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0016	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2582	side_1_coverage=1.07	side_1_discordant_count=2	side_1_unpaired_count=659	side_2_annotate_key=gene	side_2_concordant_count=3321	side_2_coverage=1.37	side_2_discordant_count=2	side_2_unpaired_count=4640
DP	2109	.	REL606	1592781	-1	REL606	2684221	1	background_e_value=9.900e+01	candidate_discordant_count=111	concordant_count=2725.5	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3101	side_1_coverage=1.28	side_1_discordant_count=5	side_1_unpaired_count=780	side_2_annotate_key=gene	side_2_concordant_count=2350	side_2_coverage=0.97	side_2_discordant_count=5	side_2_unpaired_count=548
PD	2110	.	REL606	1608479	-1	REL606	1616163	1	ambiguous_pair_count=0	candidate_covering_count=251	censoring_corrected_z_score=27.38	distinct_pair_count=90	frequency=1.0000	frequency_lower=0.9881	frequency_upper=1.0000	normal_pair_count=0	position_range=1078	score=17.1	seed_z_score=27.42	shifted_pair_count=251	side_1_annotate_key=gene	side_1_gene_name=IS3	side_1_gene_position=noncoding (560/1255 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_2_annotate_key=gene	side_2_gene_name=IS3	side_2_gene_position=noncoding (690/1255 nt)	side_2_gene_product=repeat region	side_2_gene_strand=>	size_shift=7683	size_shift_lower=7642	size_shift_upper=7710	total_pair_count=251
DP	2111	.	REL606	1616898	1	REL606	4176561	-1	background_e_value=1.418e-43	candidate_discordant_count=42	concordant_count=1711.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0028	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1419	side_1_coverage=0.59	side_1_discordant_count=1	side_1_gene_name=ECB_01526/ECB_01527	side_1_gene_position=intergenic (-23/-170)	side_1_gene_product=putative pathogenicity island protein (fragment)/putative lipoprotein	side_1_gene_strand=</>	side_1_locus_tag=ECB_01526/ECB_01527	side_1_unpaired_count=815	side_2_annotate_key=gene	side_2_concordant_count=2004	side_2_coverage=0.83	side_2_discordant_count=1	side_2_gene_name=nudC	side_2_gene_position=coding (47/774 nt)	side_2_gene_product=NADH pyrophosphatase	side_2_gene_strand=>	side_2_locus_tag=ECB_03873	side_2_unpaired_count=520
DP	2112	.	REL606	1619751	1	REL606	4195878	1	background_e_value=0.000e+00	candidate_discordant_count=599	concordant_count=2862.5	discordant_count=11	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3408	side_1_coverage=1.41	side_1_discordant_count=11	side_1_unpaired_count=866	side_2_annotate_key=gene	side_2_concordant_count=2317	side_2_coverage=0.96	side_2_discordant_count=11	side_2_unpaired_count=892
PD	2113	.	REL606	1651973	-1	REL606	1651974	1	ambiguous_pair_count=42	candidate_covering_count=1236	distinct_pair_count=411	frequency=0.9832	frequency_lower=0.9758	frequency_upper=0.9889	normal_pair_count=20	position_range=4	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-66	score=97.9	seed_z_score=-59.99	shifted_pair_count=1174	side_1_annotate_key=gene	side_1_gene_name=ydgG	side_1_gene_position=coding (866/1035 nt)	side_1_gene_product=predicted inner membrane protein	side_1_gene_strand=>	side_1_locus_tag=ECB_01570	side_2_annotate_key=gene	side_2_gene_name=ydgG	side_2_gene_position=coding (867/1035 nt)	side_2_gene_product=predicted inner membrane protein	side_2_gene_strand=>	side_2_locus_tag=ECB_01570	size_shift=-1377	size_shift_lower=-1381	size_shift_upper=-1373	total_pair_count=1236
DP	2114	.	REL606	1674170	1	REL606	3902016	1	background_e_value=1.822e-03	candidate_discordant_count=10	concordant_count=1611.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0029	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2669	side_1_coverage=1.10	side_1_discordant_count=2	side_1_unpaired_count=615	side_2_annotate_key=gene	side_2_concordant_count=553	side_2_coverage=0.23	side_2_discordant_count=2	side_2_unpaired_count=10464
PD	2115	.	REL606	1729045	-1	REL606	1729046	1	ambiguous_pair_count=119	candidate_covering_count=1442	distinct_pair_count=422	frequency=0.8700	frequency_lower=0.8538	frequency_upper=0.8850	normal_pair_count=172	position_range=5	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-13	score=59.3	seed_z_score=-47.32	shifted_pair_count=1151	side_1_annotate_key=gene	side_1_gene_name=ydhV	side_1_gene_position=coding (2053/2103 nt)	side_1_gene_product=predicted oxidoreductase	side_1_gene_strand=<	side_1_locus_tag=ECB_01642	side_2_annotate_key=gene	side_2_gene_name=ydhV	side_2_gene_position=coding (2052/2103 nt)	side_2_gene_product=predicted oxidoreductase	side_2_gene_strand=<	side_2_locus_tag=ECB_01642	size_shift=-1430	size_shift_lower=-1431	size_shift_upper=-1430	total_pair_count=1442
PD	2116	.	REL606	1776433	-1	REL606	1776434	1	ambiguous_pair_count=61	candidate_covering_count=1394	distinct_pair_count=504	frequency=0.9865	frequency_lower=0.9800	frequency_upper=0.9913	normal_pair_count=18	position_range=0	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=19	score=111.4	seed_z_score=-63.83	shifted_pair_count=1315	side_1_annotate_key=gene	side_1_gene_name=pheS/pheM	side_1_gene_position=intergenic (-224/+60)	side_1_gene_product=phenylalanyl-tRNA synthetase alpha subunit/phenylalanyl-tRNA synthetase operon leader peptide	side_1_gene_strand=</<	side_1_locus_tag=ECB_01683/ECB_01684	side_2_annotate_key=gene	side_2_gene_name=pheS/pheM	side_2_gene_position=intergenic (-225/+59)	side_2_gene_product=phenylalanyl-tRNA synthetase alpha subunit/phenylalanyl-tRNA synthetase operon leader peptide	side_2_gene_strand=</<	side_2_locus_tag=ECB_01683/ECB_01684	size_shift=-1462	size_shift_lower=-1468	size_shift_upper=-1457	total_pair_count=1394
DP	2117	.	REL606	2032614	-1	REL606	2055977	1	background_e_value=0.000e+00	candidate_discordant_count=1727	concordant_count=180.0	discordant_count=1694	distinct_discordant_count=658	expected_concordant_count=2420.3	frequency=0.7852	frequency_lower=0.7605	frequency_upper=0.8084	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.27	side_1_annotate_key=gene	side_1_concordant_count=91	side_1_coverage=0.04	side_1_discordant_count=1694	side_1_gene_name=manB	side_1_gene_position=coding (184/1365 nt)	side_1_gene_product=Phosphomannomutase	side_1_gene_strand=<	side_1_locus_tag=ECB_01932	side_1_unpaired_count=588	side_2_annotate_key=gene	side_2_concordant_count=269	side_2_coverage=0.11	side_2_discordant_count=1694	side_2_gene_name=cpsG	side_2_gene_position=coding (120/1371 nt)	side_2_gene_product=phosphomannomutase	side_2_gene_strand=<	side_2_locus_tag=ECB_01954	side_2_unpaired_count=542
DP	2118	.	REL606	2056481	1	REL606	4483909	-1	background_e_value=3.325e-25	candidate_discordant_count=29	concordant_count=1703.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0028	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=591	side_1_coverage=0.24	side_1_discordant_count=1	side_1_unpaired_count=555	side_2_annotate_key=gene	side_2_concordant_count=2816	side_2_coverage=1.16	side_2_discordant_count=1	side_2_unpaired_count=573
DP	2119	.	REL606	2058703	1	REL606	4179552	-1	background_e_value=2.121e-09	candidate_discordant_count=16	concordant_count=2307.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2142	side_1_coverage=0.89	side_1_discordant_count=4	side_1_unpaired_count=585	side_2_annotate_key=gene	side_2_concordant_count=2473	side_2_coverage=1.02	side_2_discordant_count=4	side_2_unpaired_count=500
DP	2120	.	REL606	2059631	1	REL606	2086206	-1	background_e_value=0.000e+00	candidate_discordant_count=416	concordant_count=1437.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0007	frequency_lower=0.0000	frequency_upper=0.0033	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2632	side_1_coverage=1.09	side_1_discordant_count=1	side_1_gene_name=wcaG	side_1_gene_position=coding (765/966 nt)	side_1_gene_product=bifunctional GDP-fucose synthetase: GDP-4-dehydro-6-deoxy-D-mannose epimerase/ GDP-4-dehydro-6-L-deoxygalactose reductase	side_1_gene_strand=<	side_1_locus_tag=ECB_01958	side_1_unpaired_count=639	side_2_annotate_key=gene	side_2_concordant_count=243	side_2_coverage=0.10	side_2_discordant_count=1	side_2_gene_name=yegL/yegM	side_2_gene_position=intergenic (-627/-918)	side_2_gene_product=hypothetical protein/multidrug efflux system, subunit A	side_2_gene_strand=</>	side_2_locus_tag=ECB_01978/ECB_01979	side_2_unpaired_count=1119
DP	2121	.	REL606	2063224	1	REL606	3344758	-1	background_e_value=2.761e-21	candidate_discordant_count=26	concordant_count=2618.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2396	side_1_coverage=0.99	side_1_discordant_count=1	side_1_unpaired_count=678	side_2_annotate_key=gene	side_2_concordant_count=2840	side_2_coverage=1.17	side_2_discordant_count=1	side_2_unpaired_count=657
DP	2122	.	REL606	2075521	-1	REL606	4036388	1	background_e_value=8.500e+01	candidate_discordant_count=15	concordant_count=2220.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2265	side_1_coverage=0.94	side_1_discordant_count=1	side_1_unpaired_count=606	side_2_annotate_key=gene	side_2_concordant_count=2175	side_2_coverage=0.90	side_2_discordant_count=1	side_2_unpaired_count=535
DP	2123	.	REL606	2076060	-1	REL606	2690209	1	background_e_value=9.300e+01	candidate_discordant_count=53	concordant_count=2415.0	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2273	side_1_coverage=0.94	side_1_discordant_count=6	side_1_unpaired_count=642	side_2_annotate_key=gene	side_2_concordant_count=2557	side_2_coverage=1.06	side_2_discordant_count=6	side_2_unpaired_count=519
DP	2124	.	REL606	2083452	-1	REL606	4572669	1	background_e_value=1.028e+00	candidate_discordant_count=23	concordant_count=2199.5	discordant_count=7	distinct_discordant_count=2	expected_concordant_count=2420.3	frequency=0.0009	frequency_lower=0.0002	frequency_upper=0.0029	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2481	side_1_coverage=1.03	side_1_discordant_count=7	side_1_gene_name=yegI	side_1_gene_position=coding (714/1941 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=<	side_1_locus_tag=ECB_01976	side_1_unpaired_count=666	side_2_annotate_key=gene	side_2_concordant_count=1918	side_2_coverage=0.79	side_2_discordant_count=7	side_2_gene_name=hpaA	side_2_gene_position=coding (212/891 nt)	side_2_gene_product=HpaA	side_2_gene_strand=<	side_2_locus_tag=ECB_04223	side_2_unpaired_count=513
DP	2125	.	REL606	2083662	-1	REL606	3911674	1	background_e_value=7.100e+01	candidate_discordant_count=26	concordant_count=2395.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2522	side_1_coverage=1.04	side_1_discordant_count=1	side_1_unpaired_count=773	side_2_annotate_key=gene	side_2_concordant_count=2269	side_2_coverage=0.94	side_2_discordant_count=1	side_2_unpaired_count=563
DP	2126	.	REL606	2085333	-1	REL606	4438252	-1	background_e_value=4.304e-42	candidate_discordant_count=41	concordant_count=1646.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0029	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1171	side_1_coverage=0.48	side_1_discordant_count=1	side_1_unpaired_count=1064	side_2_annotate_key=gene	side_2_concordant_count=2122	side_2_coverage=0.88	side_2_discordant_count=1	side_2_unpaired_count=582
DP	2127	.	REL606	2086592	-1	REL606	2122436	1	background_e_value=0.000e+00	candidate_discordant_count=1494	concordant_count=0.0	discordant_count=1494	distinct_discordant_count=541	expected_concordant_count=2420.3	frequency=1.0000	frequency_lower=0.9945	frequency_upper=1.0000	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.22	side_1_annotate_key=gene	side_1_concordant_count=0	side_1_coverage=0.00	side_1_discordant_count=1494	side_1_gene_name=yegL/yegM	side_1_gene_position=intergenic (-1013/-532)	side_1_gene_product=hypothetical protein/multidrug efflux system, subunit A	side_1_gene_strand=</>	side_1_locus_tag=ECB_01978/ECB_01979	side_1_unpaired_count=1266	side_2_annotate_key=gene	side_2_concordant_count=0	side_2_coverage=0.00	side_2_discordant_count=1494	side_2_gene_name=ECB_02013	side_2_gene_position=coding (190/216 nt)	side_2_gene_product=conserved hypothetical protein; putative exported protein	side_2_gene_strand=<	side_2_locus_tag=ECB_02013	side_2_unpaired_count=726
PD	2128	.	REL606	2157885	-1	REL606	2157886	1	ambiguous_pair_count=53	candidate_covering_count=971	distinct_pair_count=367	frequency=0.9804	frequency_lower=0.9711	frequency_upper=0.9873	normal_pair_count=18	position_range=8	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-70	score=75.6	seed_z_score=-53.04	shifted_pair_count=900	side_1_annotate_key=gene	side_1_gene_name=yehM	side_1_gene_position=coding (995/2280 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=>	side_1_locus_tag=ECB_02049	side_2_annotate_key=gene	side_2_gene_name=yehM	side_2_gene_position=coding (996/2280 nt)	side_2_gene_product=hypothetical protein	side_2_gene_strand=>	side_2_locus_tag=ECB_02049	size_shift=-1373	size_shift_lower=-1377	size_shift_upper=-1368	total_pair_count=971
DP	2129	.	REL606	2161396	1	REL606	4623998	-1	background_e_value=0.000e+00	candidate_discordant_count=227	concordant_count=2793.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2881	side_1_coverage=1.19	side_1_discordant_count=2	side_1_unpaired_count=576	side_2_annotate_key=gene	side_2_concordant_count=2705	side_2_coverage=1.12	side_2_discordant_count=2	side_2_unpaired_count=573
PD	2130	.	REL606	2170658	-1	REL606	2170659	1	ambiguous_pair_count=69	candidate_covering_count=1104	distinct_pair_count=402	frequency=0.9865	frequency_lower=0.9789	frequency_upper=0.9918	normal_pair_count=14	position_range=12	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-33	score=86.6	seed_z_score=-56.57	shifted_pair_count=1021	side_1_annotate_key=gene	side_1_gene_name=yehZ	side_1_gene_position=coding (21/918 nt)	side_1_gene_product=predicted transporter subunit: periplasmic-binding component of ABC superfamily	side_1_gene_strand=<	side_1_locus_tag=ECB_02061	side_2_annotate_key=gene	side_2_gene_name=yehZ	side_2_gene_position=coding (20/918 nt)	side_2_gene_product=predicted transporter subunit: periplasmic-binding component of ABC superfamily	side_2_gene_strand=<	side_2_locus_tag=ECB_02061	size_shift=-1410	size_shift_lower=-1417	size_shift_upper=-1393	total_pair_count=1104
DP	2131	.	REL606	2258559	-1	REL606	4570347	1	background_e_value=7.458e-02	candidate_discordant_count=25	concordant_count=2324.0	discordant_count=8	distinct_discordant_count=3	expected_concordant_count=2420.3	frequency=0.0013	frequency_lower=0.0004	frequency_upper=0.0033	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2555	side_1_coverage=1.06	side_1_discordant_count=8	side_1_gene_name=yojI	side_1_gene_position=coding (161/1644 nt)	side_1_gene_product=fused predicted multidrug transport subunits of ABC superfamily: membrane component/ATP-binding component	side_1_gene_strand=<	side_1_locus_tag=ECB_02138	side_1_unpaired_count=991	side_2_annotate_key=gene	side_2_concordant_count=2093	side_2_coverage=0.86	side_2_discordant_count=8	side_2_gene_name=hpaB	side_2_gene_position=coding (1393/1563 nt)	side_2_gene_product=4-hydroxyphenylacetate 3-monooxygenase	side_2_gene_strand=<	side_2_locus_tag=ECB_04222	side_2_unpaired_count=486
DP	2132	.	REL606	2294322	-1	REL606	2693420	1	background_e_value=8.800e+01	candidate_discordant_count=195	concordant_count=2649.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2932	side_1_coverage=1.21	side_1_discordant_count=2	side_1_unpaired_count=611	side_2_annotate_key=gene	side_2_concordant_count=2367	side_2_coverage=0.98	side_2_discordant_count=2	side_2_unpaired_count=501
PD	2133	.	REL606	2448494	-1	REL606	2448495	1	ambiguous_pair_count=51	candidate_covering_count=1416	censoring_corrected_z_score=-64.19	distinct_pair_count=463	frequency=0.9751	frequency_lower=0.9670	frequency_upper=0.9816	normal_pair_count=34	position_range=0	repeat_size_candidates=IS150,IS186	score=112.7	seed_z_score=-64.22	shifted_pair_count=1331	side_1_annotate_key=gene	side_1_gene_name=nupC/yfeA	side_1_gene_position=intergenic (+25/+25)	side_1_gene_product=nucleoside (except guanosine) transporter/predicted diguanylate cyclase	side_1_gene_strand=>/<	side_1_locus_tag=ECB_02302/ECB_02303	side_2_annotate_key=gene	side_2_gene_name=nupC/yfeA	side_2_gene_position=intergenic (+26/+24)	side_2_gene_product=nucleoside (except guanosine) transporter/predicted diguanylate cyclase	side_2_gene_strand=>/<	side_2_locus_tag=ECB_02302/ECB_02303	size_shift=-1391	size_shift_lower=-1398	size_shift_upper=-1379	total_pair_count=1416
DP	2134	.	REL606	2516234	-1	REL606	4021509	1	background_e_value=9.900e+01	candidate_discordant_count=129	concordant_count=2778.5	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2943	side_1_coverage=1.22	side_1_discordant_count=5	side_1_unpaired_count=631	side_2_annotate_key=gene	side_2_concordant_count=2614	side_2_coverage=1.08	side_2_discordant_count=5	side_2_unpaired_count=595
DP	2135	.	REL606	2549367	-1	REL606	4567691	1	background_e_value=9.700e+01	candidate_discordant_count=76	concordant_count=2189.5	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2361	side_1_coverage=0.98	side_1_discordant_count=6	side_1_unpaired_count=618	side_2_annotate_key=gene	side_2_concordant_count=2018	side_2_coverage=0.83	side_2_discordant_count=6	side_2_unpaired_count=502
DP	2136	.	REL606	2559928	1	REL606	3901639	1	background_e_value=2.720e-16	candidate_discordant_count=22	concordant_count=1179.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0008	frequency_lower=0.0000	frequency_upper=0.0040	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2228	side_1_coverage=0.92	side_1_discordant_count=4	side_1_gene_name=yfgM	side_1_gene_position=coding (175/621 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=<	side_1_locus_tag=ECB_02405	side_1_unpaired_count=572	side_2_annotate_key=gene	side_2_concordant_count=131	side_2_coverage=0.05	side_2_discordant_count=4	side_2_gene_name=yieO	side_2_gene_position=coding (781/1428 nt)	side_2_gene_product=predicted multidrug or homocysteine efflux system	side_2_gene_strand=<	side_2_locus_tag=ECB_03640	side_2_unpaired_count=8197
DP	2137	.	REL606	2567502	-1	REL606	2720787	1	background_e_value=1.310e+02	candidate_discordant_count=37	concordant_count=2321.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2417	side_1_coverage=1.00	side_1_discordant_count=4	side_1_unpaired_count=463	side_2_annotate_key=gene	side_2_concordant_count=2226	side_2_coverage=0.92	side_2_discordant_count=3	side_2_unpaired_count=422
DP	2138	.	REL606	2575845	-1	REL606	4199558	1	background_e_value=1.120e+02	candidate_discordant_count=19	concordant_count=2585.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2691	side_1_coverage=1.11	side_1_discordant_count=2	side_1_unpaired_count=639	side_2_annotate_key=gene	side_2_concordant_count=2480	side_2_coverage=1.02	side_2_discordant_count=2	side_2_unpaired_count=676
DP	2139	.	REL606	2576085	-1	REL606	3933125	1	background_e_value=5.442e+00	candidate_discordant_count=10	concordant_count=2480.5	discordant_count=3	distinct_discordant_count=2	expected_concordant_count=2420.3	frequency=0.0008	frequency_lower=0.0001	frequency_upper=0.0025	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2736	side_1_coverage=1.13	side_1_discordant_count=3	side_1_gene_name=pepB	side_1_gene_position=coding (1093/1284 nt)	side_1_gene_product=aminopeptidase B	side_1_gene_strand=<	side_1_locus_tag=ECB_02415	side_1_unpaired_count=653	side_2_annotate_key=gene	side_2_concordant_count=2225	side_2_coverage=0.92	side_2_discordant_count=3	side_2_gene_name=wecC	side_2_gene_position=coding (66/1263 nt)	side_2_gene_product=UDP-N-acetyl-D-mannosaminuronic acid dehydrogenase	side_2_gene_strand=>	side_2_locus_tag=ECB_03665	side_2_unpaired_count=622
DP	2140	.	REL606	2576647	-1	REL606	3127227	1	background_e_value=8.100e+01	candidate_discordant_count=66	concordant_count=2749.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2498	side_1_coverage=1.03	side_1_discordant_count=2	side_1_unpaired_count=635	side_2_annotate_key=gene	side_2_concordant_count=3000	side_2_coverage=1.24	side_2_discordant_count=2	side_2_unpaired_count=584
DP	2141	.	REL606	2627438	1	REL606	2631903	-1	background_e_value=1.720e-10	candidate_discordant_count=17	concordant_count=2252.0	discordant_count=56	distinct_discordant_count=20	expected_concordant_count=2420.3	frequency=0.0088	frequency_lower=0.0058	frequency_upper=0.0128	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.01	reject=DISCORDANT_PAIR_FREQUENCY	side_1_annotate_key=gene	side_1_concordant_count=2226	side_1_coverage=0.92	side_1_discordant_count=73	side_1_gene_name=lepA	side_1_gene_position=coding (1180/1800 nt)	side_1_gene_product=GTP-binding protein LepA	side_1_gene_strand=<	side_1_locus_tag=ECB_02463	side_1_unpaired_count=573	side_2_annotate_key=gene	side_2_concordant_count=2278	side_2_coverage=0.94	side_2_discordant_count=77	side_2_gene_name=rpoE/nadB	side_2_gene_position=intergenic (-398/-10)	side_2_gene_product=RNA polymerase, sigma 24 (sigma E) factor/L-aspartate oxidase	side_2_gene_strand=</>	side_2_locus_tag=ECB_02467/ECB_02468	side_2_unpaired_count=612
DP	2142	.	REL606	2638173	-1	REL606	4158621	1	background_e_value=1.020e+02	candidate_discordant_count=27	concordant_count=2578.0	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2742	side_1_coverage=1.13	side_1_discordant_count=3	side_1_unpaired_count=545	side_2_annotate_key=gene	side_2_concordant_count=2414	side_2_coverage=1.00	side_2_discordant_count=3	side_2_unpaired_count=524
PD	2143	.	REL606	2655777	-1	REL606	2655778	1	ambiguous_pair_count=52	candidate_covering_count=996	censoring_corrected_z_score=-52.73	distinct_pair_count=327	frequency=0.9629	frequency_lower=0.9511	frequency_upper=0.9725	normal_pair_count=35	position_range=6	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-59	score=74.7	seed_z_score=-52.80	shifted_pair_count=909	side_1_annotate_key=gene	side_1_gene_name=yfiH	side_1_gene_position=coding (666/732 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=<	side_1_locus_tag=ECB_02483	side_2_annotate_key=gene	side_2_gene_name=yfiH	side_2_gene_position=coding (665/732 nt)	side_2_gene_product=hypothetical protein	side_2_gene_strand=<	side_2_locus_tag=ECB_02483	size_shift=-1384	size_shift_lower=-1398	size_shift_upper=-1376	total_pair_count=996
DP	2144	.	REL606	2663258	-1	REL606	4037885	1	background_e_value=1.231e+01	candidate_discordant_count=20	concordant_count=2598.5	discordant_count=2	distinct_discordant_count=2	expected_concordant_count=2420.3	frequency=0.0008	frequency_lower=0.0001	frequency_upper=0.0024	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2793	side_1_coverage=1.15	side_1_discordant_count=2	side_1_gene_name=yfiL/yfiR	side_1_gene_position=intergenic (+126/-24)	side_1_gene_product=hypothetical protein/hypothetical protein	side_1_gene_strand=>/>	side_1_locus_tag=ECB_02491/ECB_02492	side_1_unpaired_count=642	side_2_annotate_key=gene	side_2_concordant_count=2404	side_2_coverage=0.99	side_2_discordant_count=2	side_2_gene_name=bipA	side_2_gene_position=coding (1221/1824 nt)	side_2_gene_product=GTP-binding protein	side_2_gene_strand=>	side_2_locus_tag=ECB_03756	side_2_unpaired_count=555
PD	2145	.	REL606	2899618	-1	REL606	2899619	1	ambiguous_pair_count=56	candidate_covering_count=1240	distinct_pair_count=418	frequency=0.9755	frequency_lower=0.9668	frequency_upper=0.9824	normal_pair_count=29	position_range=5	repeat_size_candidates=IS150,IS186	score=97.7	seed_z_score=-59.93	shifted_pair_count=1155	side_1_annotate_key=gene	side_1_gene_name=yqeB	side_1_gene_position=coding (377/1626 nt)	side_1_gene_product=conserved protein with NAD(P)-binding Rossman fold	side_1_gene_strand=<	side_1_locus_tag=ECB_02708	side_2_annotate_key=gene	side_2_gene_name=yqeB	side_2_gene_position=coding (376/1626 nt)	side_2_gene_product=conserved protein with NAD(P)-binding Rossman fold	side_2_gene_strand=<	side_2_locus_tag=ECB_02708	size_shift=-1412	size_shift_lower=-1415	size_shift_upper=-1408	total_pair_count=1240
DP	2146	.	REL606	2918952	-1	REL606	3918788	1	background_e_value=9.500e+01	candidate_discordant_count=85	concordant_count=2228.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2615	side_1_coverage=1.08	side_1_discordant_count=1	side_1_unpaired_count=649	side_2_annotate_key=gene	side_2_concordant_count=1841	side_2_coverage=0.76	side_2_discordant_count=1	side_2_unpaired_count=434
DP	2147	.	REL606	2923567	-1	REL606	4565354	1	background_e_value=7.200e+01	candidate_discordant_count=96	concordant_count=2309.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2532	side_1_coverage=1.05	side_1_discordant_count=2	side_1_unpaired_count=509	side_2_annotate_key=gene	side_2_concordant_count=2087	side_2_coverage=0.86	side_2_discordant_count=2	side_2_unpaired_count=518
DP	2148	.	REL606	2933912	-1	REL606	4600677	1	background_e_value=7.600e+01	candidate_discordant_count=14	concordant_count=2131.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2078	side_1_coverage=0.86	side_1_discordant_count=1	side_1_unpaired_count=584	side_2_annotate_key=gene	side_2_concordant_count=2184	side_2_coverage=0.90	side_2_discordant_count=1	side_2_unpaired_count=712
DP	2149	.	REL606	2938669	-1	REL606	3147962	1	background_e_value=1.220e+02	candidate_discordant_count=54	concordant_count=2552.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2684	side_1_coverage=1.11	side_1_discordant_count=4	side_1_unpaired_count=595	side_2_annotate_key=gene	side_2_concordant_count=2421	side_2_coverage=1.00	side_2_discordant_count=4	side_2_unpaired_count=532
DP	2150	.	REL606	3092550	-1	REL606	3103614	1	background_e_value=1.317e-11	candidate_discordant_count=18	concordant_count=2385.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2473	side_1_coverage=1.02	side_1_discordant_count=1	side_1_unpaired_count=553	side_2_annotate_key=gene	side_2_concordant_count=2297	side_2_coverage=0.95	side_2_discordant_count=1	side_2_unpaired_count=495
DP	2151	.	REL606	3170578	-1	REL606	4169878	1	background_e_value=9.400e+01	candidate_discordant_count=16	concordant_count=2685.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2547	side_1_coverage=1.05	side_1_discordant_count=2	side_1_unpaired_count=662	side_2_annotate_key=gene	side_2_concordant_count=2823	side_2_coverage=1.17	side_2_discordant_count=2	side_2_unpaired_count=494
DP	2152	.	REL606	3185955	-1	REL606	4571594	1	background_e_value=1.100e+02	candidate_discordant_count=29	concordant_count=2161.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2230	side_1_coverage=0.92	side_1_discordant_count=4	side_1_unpaired_count=640	side_2_annotate_key=gene	side_2_concordant_count=2092	side_2_coverage=0.86	side_2_discordant_count=4	side_2_unpaired_count=530
DP	2153	.	REL606	3191693	-1	REL606	3912896	1	background_e_value=1.150e+02	candidate_discordant_count=53	concordant_count=2346.5	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2659	side_1_coverage=1.10	side_1_discordant_count=6	side_1_unpaired_count=573	side_2_annotate_key=gene	side_2_concordant_count=2034	side_2_coverage=0.84	side_2_discordant_count=6	side_2_unpaired_count=490
DP	2154	.	REL606	3222044	-1	REL606	4576555	1	background_e_value=1.050e+02	candidate_discordant_count=15	concordant_count=2598.5	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2778	side_1_coverage=1.15	side_1_discordant_count=5	side_1_unpaired_count=856	side_2_annotate_key=gene	side_2_concordant_count=2419	side_2_coverage=1.00	side_2_discordant_count=5	side_2_unpaired_count=523
PD	2155	.	REL606	3268051	-1	REL606	3268052	1	ambiguous_pair_count=52	candidate_covering_count=1524	censoring_corrected_z_score=-66.57	distinct_pair_count=510	frequency=0.9721	frequency_lower=0.9640	frequency_upper=0.9788	normal_pair_count=41	position_range=12	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=32	score=121.5	seed_z_score=-66.58	shifted_pair_count=1431	side_1_annotate_key=gene	side_1_gene_name=yhbE/rpmA	side_1_gene_position=intergenic (-82/+45)	side_1_gene_product=conserved inner membrane protein/50S ribosomal protein L27	side_1_gene_strand=</<	side_1_locus_tag=ECB_03049/ECB_03050	side_2_annotate_key=gene	side_2_gene_name=yhbE/rpmA	side_2_gene_position=intergenic (-83/+44)	side_2_gene_product=conserved inner membrane protein/50S ribosomal protein L27	side_2_gene_strand=</<	side_2_locus_tag=ECB_03049/ECB_03050	size_shift=-1475	size_shift_lower=-1482	size_shift_upper=-1474	total_pair_count=1524
DP	2156	.	REL606	3359860	1	REL606	3903698	1	background_e_value=1.334e-02	candidate_discordant_count=9	concordant_count=2104.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2530	side_1_coverage=1.05	side_1_discordant_count=1	side_1_unpaired_count=573	side_2_annotate_key=gene	side_2_concordant_count=1678	side_2_coverage=0.69	side_2_discordant_count=1	side_2_unpaired_count=16645
DP	2157	.	REL606	3388285	-1	REL606	4030516	1	background_e_value=1.040e+02	candidate_discordant_count=17	concordant_count=2569.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2397	side_1_coverage=0.99	side_1_discordant_count=4	side_1_unpaired_count=549	side_2_annotate_key=gene	side_2_concordant_count=2741	side_2_coverage=1.13	side_2_discordant_count=4	side_2_unpaired_count=861
DP	2158	.	REL606	3388504	-1	REL606	3946421	1	background_e_value=9.600e+01	candidate_discordant_count=9	concordant_count=2385.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2317	side_1_coverage=0.96	side_1_discordant_count=1	side_1_unpaired_count=571	side_2_annotate_key=gene	side_2_concordant_count=2453	side_2_coverage=1.01	side_2_discordant_count=1	side_2_unpaired_count=627
DP	2159	.	REL606	3414851	-1	REL606	3913153	1	background_e_value=9.900e+01	candidate_discordant_count=21	concordant_count=2287.0	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2643	side_1_coverage=1.09	side_1_discordant_count=5	side_1_unpaired_count=560	side_2_annotate_key=gene	side_2_concordant_count=1931	side_2_coverage=0.80	side_2_discordant_count=5	side_2_unpaired_count=504
DP	2160	.	REL606	3416350	-1	REL606	4160051	1	background_e_value=9.000e+01	candidate_discordant_count=9	concordant_count=2463.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2716	side_1_coverage=1.12	side_1_discordant_count=2	side_1_unpaired_count=586	side_2_annotate_key=gene	side_2_concordant_count=2211	side_2_coverage=0.91	side_2_discordant_count=2	side_2_unpaired_count=562
DP	2161	.	REL606	3416534	-1	REL606	4219149	1	background_e_value=7.100e+01	candidate_discordant_count=15	concordant_count=2470.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2758	side_1_coverage=1.14	side_1_discordant_count=2	side_1_unpaired_count=595	side_2_annotate_key=gene	side_2_concordant_count=2182	side_2_coverage=0.90	side_2_discordant_count=2	side_2_unpaired_count=595
DP	2162	.	REL606	3418077	-1	REL606	3457306	1	background_e_value=1.533e-68	candidate_discordant_count=58	concordant_count=2522.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2820	side_1_coverage=1.17	side_1_discordant_count=2	side_1_unpaired_count=569	side_2_annotate_key=gene	side_2_concordant_count=2225	side_2_coverage=0.92	side_2_discordant_count=2	side_2_unpaired_count=546
DP	2163	.	REL606	3426157	-1	REL606	4231704	1	background_e_value=8.500e+01	candidate_discordant_count=9	concordant_count=2703.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2560	side_1_coverage=1.06	side_1_discordant_count=4	side_1_unpaired_count=601	side_2_annotate_key=gene	side_2_concordant_count=2847	side_2_coverage=1.18	side_2_discordant_count=4	side_2_unpaired_count=671
DP	2164	.	REL606	3435431	-1	REL606	4244135	1	background_e_value=1.290e+02	candidate_discordant_count=16	concordant_count=2159.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2328	side_1_coverage=0.96	side_1_discordant_count=2	side_1_unpaired_count=4735	side_2_annotate_key=gene	side_2_concordant_count=1990	side_2_coverage=0.82	side_2_discordant_count=2	side_2_unpaired_count=584
DP	2165	.	REL606	3440208	-1	REL606	3451264	1	background_e_value=1.989e-33	candidate_discordant_count=35	concordant_count=2238.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2410	side_1_coverage=1.00	side_1_discordant_count=5	side_1_unpaired_count=612	side_2_annotate_key=gene	side_2_concordant_count=2066	side_2_coverage=0.85	side_2_discordant_count=4	side_2_unpaired_count=564
DP	2166	.	REL606	3467452	-1	REL606	4569777	1	background_e_value=1.020e+02	candidate_discordant_count=16	concordant_count=2355.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2472	side_1_coverage=1.02	side_1_discordant_count=1	side_1_unpaired_count=531	side_2_annotate_key=gene	side_2_concordant_count=2239	side_2_coverage=0.93	side_2_discordant_count=1	side_2_unpaired_count=536
DP	2167	.	REL606	3507631	-1	REL606	3767753	1	background_e_value=2.736e-06	candidate_discordant_count=13	concordant_count=2296.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2132	side_1_coverage=0.88	side_1_discordant_count=2	side_1_unpaired_count=593	side_2_annotate_key=gene	side_2_concordant_count=2460	side_2_coverage=1.02	side_2_discordant_count=2	side_2_unpaired_count=570
PD	2168	.	REL606	3511245	-1	REL606	3511246	1	ambiguous_pair_count=29	candidate_covering_count=1087	distinct_pair_count=376	frequency=0.9820	frequency_lower=0.9738	frequency_upper=0.9882	normal_pair_count=19	position_range=16	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=30	score=86.4	seed_z_score=-56.50	shifted_pair_count=1039	side_1_annotate_key=gene	side_1_gene_name=yhhX	side_1_gene_position=coding (1014/1038 nt)	side_1_gene_product=predicted oxidoreductase with NAD(P)-binding Rossmann-fold domain	side_1_gene_strand=<	side_1_locus_tag=ECB_03291	side_2_annotate_key=gene	side_2_gene_name=yhhX	side_2_gene_position=coding (1013/1038 nt)	side_2_gene_product=predicted oxidoreductase with NAD(P)-binding Rossmann-fold domain	side_2_gene_strand=<	side_2_locus_tag=ECB_03291	size_shift=-1473	size_shift_lower=-1493	size_shift_upper=-1465	total_pair_count=1087
DP	2169	.	REL606	3524878	-1	REL606	3618565	1	background_e_value=1.720e-10	candidate_discordant_count=17	concordant_count=1708.0	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0028	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1832	side_1_coverage=0.76	side_1_discordant_count=3	side_1_unpaired_count=487	side_2_annotate_key=gene	side_2_concordant_count=1584	side_2_coverage=0.65	side_2_discordant_count=3	side_2_unpaired_count=496
DP	2170	.	REL606	3586427	1	REL606	3590859	-1	background_e_value=5.033e-32	candidate_discordant_count=34	concordant_count=2857.0	discordant_count=41	distinct_discordant_count=21	expected_concordant_count=2420.3	frequency=0.0073	frequency_lower=0.0049	frequency_upper=0.0105	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.01	reject=DISCORDANT_PAIR_FREQUENCY	side_1_annotate_key=gene	side_1_concordant_count=2663	side_1_coverage=1.10	side_1_discordant_count=62	side_1_gene_name=hdeA/hdeD	side_1_gene_position=intergenic (-196/-59)	side_1_gene_product=stress response protein acid-resistance protein/acid-resistance membrane protein	side_1_gene_strand=</>	side_1_locus_tag=ECB_03358/ECB_03359	side_1_unpaired_count=575	side_2_annotate_key=gene	side_2_concordant_count=3051	side_2_coverage=1.26	side_2_discordant_count=73	side_2_gene_name=yhiV	side_2_gene_position=coding (955/3114 nt)	side_2_gene_product=multidrug transporter, RpoS-dependent	side_2_gene_strand=>	side_2_locus_tag=ECB_03362	side_2_unpaired_count=680
DP	2171	.	REL606	3626309	-1	REL606	4574568	1	background_e_value=1.970e+02	candidate_discordant_count=12	concordant_count=2679.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2656	side_1_coverage=1.10	side_1_discordant_count=3	side_1_unpaired_count=610	side_2_annotate_key=gene	side_2_concordant_count=2703	side_2_coverage=1.12	side_2_discordant_count=3	side_2_unpaired_count=545
DP	2172	.	REL606	3632292	-1	REL606	4163019	1	background_e_value=9.800e+01	candidate_discordant_count=17	concordant_count=1730.5	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0006	frequency_lower=0.0000	frequency_upper=0.0027	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1460	side_1_coverage=0.60	side_1_discordant_count=5	side_1_unpaired_count=1482	side_2_annotate_key=gene	side_2_concordant_count=2001	side_2_coverage=0.83	side_2_discordant_count=5	side_2_unpaired_count=615
DP	2173	.	REL606	3647242	-1	REL606	3666892	1	background_e_value=4.562e-45	candidate_discordant_count=43	concordant_count=2760.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2656	side_1_coverage=1.10	side_1_discordant_count=1	side_1_unpaired_count=586	side_2_annotate_key=gene	side_2_concordant_count=2865	side_2_coverage=1.18	side_2_discordant_count=1	side_2_unpaired_count=663
DP	2174	.	REL606	3658469	-1	REL606	4214092	1	background_e_value=6.700e+01	candidate_discordant_count=15	concordant_count=2619.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3117	side_1_coverage=1.29	side_1_discordant_count=4	side_1_unpaired_count=565	side_2_annotate_key=gene	side_2_concordant_count=2121	side_2_coverage=0.88	side_2_discordant_count=4	side_2_unpaired_count=565
DP	2175	.	REL606	3658585	-1	REL606	3910003	1	background_e_value=9.500e+01	candidate_discordant_count=14	concordant_count=2935.5	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0016	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3191	side_1_coverage=1.32	side_1_discordant_count=5	side_1_unpaired_count=562	side_2_annotate_key=gene	side_2_concordant_count=2680	side_2_coverage=1.11	side_2_discordant_count=5	side_2_unpaired_count=610
DP	2176	.	REL606	3664491	-1	REL606	3847851	1	background_e_value=2.736e-06	candidate_discordant_count=13	concordant_count=3082.5	discordant_count=8	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0015	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3630	side_1_coverage=1.50	side_1_discordant_count=8	side_1_unpaired_count=696	side_2_annotate_key=gene	side_2_concordant_count=2535	side_2_coverage=1.05	side_2_discordant_count=8	side_2_unpaired_count=733
DP	2177	.	REL606	3675931	-1	REL606	3773501	1	background_e_value=1.317e-11	candidate_discordant_count=18	concordant_count=2519.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2461	side_1_coverage=1.02	side_1_discordant_count=4	side_1_unpaired_count=588	side_2_annotate_key=gene	side_2_concordant_count=2578	side_2_coverage=1.07	side_2_discordant_count=4	side_2_unpaired_count=605
DP	2178	.	REL606	3689458	-1	REL606	4564615	1	background_e_value=7.900e+01	candidate_discordant_count=14	concordant_count=2510.5	discordant_count=7	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=3012	side_1_coverage=1.24	side_1_discordant_count=7	side_1_unpaired_count=577	side_2_annotate_key=gene	side_2_concordant_count=2009	side_2_coverage=0.83	side_2_discordant_count=7	side_2_unpaired_count=500
DP	2179	.	REL606	3690914	-1	REL606	3727976	1	background_e_value=2.590e-05	candidate_discordant_count=12	concordant_count=2891.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0003	frequency_lower=0.0000	frequency_upper=0.0016	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2894	side_1_coverage=1.20	side_1_discordant_count=2	side_1_unpaired_count=576	side_2_annotate_key=gene	side_2_concordant_count=2889	side_2_coverage=1.19	side_2_discordant_count=2	side_2_unpaired_count=605
PD	2180	.	REL606	3741591	-1	REL606	3741841	1	ambiguous_pair_count=1935	candidate_covering_count=2073	censoring_corrected_z_score=23.32	distinct_pair_count=33	frequency=0.5948	frequency_lower=0.5253	frequency_upper=0.6615	normal_pair_count=62	position_range=873	score=11.3	seed_z_score=25.57	shifted_pair_count=91	side_1_annotate_key=gene	side_1_gene_name=IS1	side_1_gene_position=noncoding (375/768 nt)	side_1_gene_product=repeat region	side_1_gene_strand=<	side_2_annotate_key=gene	side_2_gene_name=IS1	side_2_gene_position=noncoding (125/768 nt)	side_2_gene_product=repeat region	side_2_gene_strand=<	size_shift=249	size_shift_lower=239	size_shift_upper=253	total_pair_count=2088
DP	2181	.	REL606	3760114	-1	REL606	3916411	1	background_e_value=9.600e+01	candidate_discordant_count=21	concordant_count=2175.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2240	side_1_coverage=0.93	side_1_discordant_count=1	side_1_unpaired_count=600	side_2_annotate_key=gene	side_2_concordant_count=2111	side_2_coverage=0.87	side_2_discordant_count=1	side_2_unpaired_count=468
DP	2182	.	REL606	3790342	-1	REL606	3832834	1	background_e_value=1.334e-02	candidate_discordant_count=9	concordant_count=2573.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2760	side_1_coverage=1.14	side_1_discordant_count=2	side_1_unpaired_count=544	side_2_annotate_key=gene	side_2_concordant_count=2387	side_2_coverage=0.99	side_2_discordant_count=2	side_2_unpaired_count=728
DP	2183	.	REL606	3798059	-1	REL606	3838748	1	background_e_value=5.195e-20	candidate_discordant_count=25	concordant_count=2562.5	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2821	side_1_coverage=1.17	side_1_discordant_count=4	side_1_unpaired_count=751	side_2_annotate_key=gene	side_2_concordant_count=2304	side_2_coverage=0.95	side_2_discordant_count=4	side_2_unpaired_count=578
DP	2184	.	REL606	3802457	-1	REL606	3912159	1	background_e_value=1.420e+02	candidate_discordant_count=17	concordant_count=2382.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2524	side_1_coverage=1.04	side_1_discordant_count=1	side_1_unpaired_count=664	side_2_annotate_key=gene	side_2_concordant_count=2241	side_2_coverage=0.93	side_2_discordant_count=1	side_2_unpaired_count=508
DP	2185	.	REL606	3844649	-1	REL606	4577650	1	background_e_value=9.200e+01	candidate_discordant_count=15	concordant_count=2186.5	discordant_count=10	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2079	side_1_coverage=0.86	side_1_discordant_count=10	side_1_unpaired_count=530	side_2_annotate_key=gene	side_2_concordant_count=2294	side_2_coverage=0.95	side_2_discordant_count=10	side_2_unpaired_count=461
DP	2186	.	REL606	3874418	-1	REL606	4307015	1	background_e_value=8.200e+01	candidate_discordant_count=14	concordant_count=2708.0	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0017	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2734	side_1_coverage=1.13	side_1_discordant_count=3	side_1_unpaired_count=433	side_2_annotate_key=gene	side_2_concordant_count=2682	side_2_coverage=1.11	side_2_discordant_count=3	side_2_unpaired_count=821
DP	2187	.	REL606	3887644	-1	REL606	3909979	1	background_e_value=1.560e+02	candidate_discordant_count=16	concordant_count=2605.0	discordant_count=7	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2520	side_1_coverage=1.04	side_1_discordant_count=7	side_1_unpaired_count=588	side_2_annotate_key=gene	side_2_concordant_count=2690	side_2_coverage=1.11	side_2_discordant_count=7	side_2_unpaired_count=610
PD	2188	.	REL606	3894240	-1	REL606	3900799	1	ambiguous_pair_count=0	candidate_covering_count=943	censoring_corrected_z_score=52.77	distinct_pair_count=354	frequency=0.9968	frequency_lower=0.9918	frequency_upper=0.9991	normal_pair_count=3	position_range=1330	score=74.8	seed_z_score=52.91	shifted_pair_count=940	side_1_annotate_key=gene	side_1_gene_name=IS150	side_1_gene_position=noncoding (687/1443 nt)	side_1_gene_product=repeat region	side_1_gene_strand=>	side_2_annotate_key=gene	side_2_gene_name=rbsR	side_2_gene_position=coding (766/993 nt)	side_2_gene_product=DNA-binding transcriptional repressor of ribose metabolism	side_2_gene_strand=>	side_2_locus_tag=ECB_03639	size_shift=6558	size_shift_lower=6548	size_shift_upper=6567	total_pair_count=943
DP	2189	.	REL606	3910003	1	REL606	4622226	-1	background_e_value=4.335e-15	candidate_discordant_count=21	concordant_count=2628.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2680	side_1_coverage=1.11	side_1_discordant_count=1	side_1_unpaired_count=610	side_2_annotate_key=gene	side_2_concordant_count=2576	side_2_coverage=1.06	side_2_discordant_count=1	side_2_unpaired_count=560
DP	2190	.	REL606	3927248	-1	REL606	4196248	1	background_e_value=1.110e+02	candidate_discordant_count=23	concordant_count=2584.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2700	side_1_coverage=1.12	side_1_discordant_count=2	side_1_unpaired_count=624	side_2_annotate_key=gene	side_2_concordant_count=2469	side_2_coverage=1.02	side_2_discordant_count=2	side_2_unpaired_count=852
DP	2191	.	REL606	3973008	-1	REL606	4568574	1	background_e_value=8.800e+01	candidate_discordant_count=16	concordant_count=2108.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0022	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2188	side_1_coverage=0.90	side_1_discordant_count=1	side_1_unpaired_count=561	side_2_annotate_key=gene	side_2_concordant_count=2029	side_2_coverage=0.84	side_2_discordant_count=1	side_2_unpaired_count=499
DP	2192	.	REL606	4003251	-1	REL606	4194578	1	background_e_value=9.300e+01	candidate_discordant_count=16	concordant_count=2439.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2395	side_1_coverage=0.99	side_1_discordant_count=3	side_1_unpaired_count=627	side_2_annotate_key=gene	side_2_concordant_count=2484	side_2_coverage=1.03	side_2_discordant_count=3	side_2_unpaired_count=747
DP	2193	.	REL606	4005389	-1	REL606	4036826	1	background_e_value=8.100e+01	candidate_discordant_count=10	concordant_count=2357.5	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2402	side_1_coverage=0.99	side_1_discordant_count=2	side_1_unpaired_count=651	side_2_annotate_key=gene	side_2_concordant_count=2313	side_2_coverage=0.96	side_2_discordant_count=2	side_2_unpaired_count=545
DP	2194	.	REL606	4006437	-1	REL606	4628377	-1	background_e_value=2.465e-08	candidate_discordant_count=15	concordant_count=2090.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2501	side_1_coverage=1.03	side_1_discordant_count=1	side_1_unpaired_count=583	side_2_annotate_key=gene	side_2_concordant_count=1680	side_2_coverage=0.69	side_2_discordant_count=1	side_2_unpaired_count=607
DP	2195	.	REL606	4033539	-1	REL606	4234661	1	background_e_value=1.510e+02	candidate_discordant_count=30	concordant_count=2321.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2332	side_1_coverage=0.96	side_1_discordant_count=1	side_1_unpaired_count=640	side_2_annotate_key=gene	side_2_concordant_count=2310	side_2_coverage=0.95	side_2_discordant_count=1	side_2_unpaired_count=696
DP	2196	.	REL606	4043424	-1	REL606	4213519	1	background_e_value=1.010e+02	candidate_discordant_count=9	concordant_count=2322.0	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2439	side_1_coverage=1.01	side_1_discordant_count=6	side_1_unpaired_count=728	side_2_annotate_key=gene	side_2_concordant_count=2205	side_2_coverage=0.91	side_2_discordant_count=6	side_2_unpaired_count=494
DP	2197	.	REL606	4068441	-1	REL606	4272723	1	background_e_value=1.370e+02	candidate_discordant_count=14	concordant_count=2350.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2799	side_1_coverage=1.16	side_1_discordant_count=1	side_1_unpaired_count=636	side_2_annotate_key=gene	side_2_concordant_count=1902	side_2_coverage=0.79	side_2_discordant_count=1	side_2_unpaired_count=1275
DP	2198	.	REL606	4078535	-1	REL606	4199971	1	background_e_value=9.000e+01	candidate_discordant_count=9	concordant_count=2426.5	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0020	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2461	side_1_coverage=1.02	side_1_discordant_count=3	side_1_unpaired_count=545	side_2_annotate_key=gene	side_2_concordant_count=2392	side_2_coverage=0.99	side_2_discordant_count=3	side_2_unpaired_count=637
DP	2199	.	REL606	4096675	-1	REL606	4363690	1	background_e_value=1.330e+02	candidate_discordant_count=12	concordant_count=1949.0	discordant_count=4	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0024	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1864	side_1_coverage=0.77	side_1_discordant_count=4	side_1_unpaired_count=547	side_2_annotate_key=gene	side_2_concordant_count=2034	side_2_coverage=0.84	side_2_discordant_count=4	side_2_unpaired_count=553
DP	2200	.	REL606	4104444	-1	REL606	4418530	1	background_e_value=9.048e+00	candidate_discordant_count=10	concordant_count=2169.5	discordant_count=2	distinct_discordant_count=2	expected_concordant_count=2420.3	frequency=0.0009	frequency_lower=0.0002	frequency_upper=0.0029	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1892	side_1_coverage=0.78	side_1_discordant_count=2	side_1_gene_name=priA	side_1_gene_position=coding (1850/2199 nt)	side_1_gene_product=primosome assembly protein PriA	side_1_gene_strand=<	side_1_locus_tag=ECB_03820	side_1_unpaired_count=566	side_2_annotate_key=gene	side_2_concordant_count=2447	side_2_coverage=1.01	side_2_discordant_count=2	side_2_gene_name=ytfG	side_2_gene_position=coding (495/861 nt)	side_2_gene_product=NAD(P)H:quinone oxidoreductase	side_2_gene_strand=<	side_2_locus_tag=ECB_04083	side_2_unpaired_count=541
PD	2201	.	REL606	4110229	-1	REL606	4110230	1	ambiguous_pair_count=34	candidate_covering_count=1003	distinct_pair_count=388	frequency=0.9794	frequency_lower=0.9701	frequency_upper=0.9863	normal_pair_count=20	position_range=12	repeat_size_candidates=IS150,IS186	score=78.9	seed_z_score=-54.12	shifted_pair_count=949	side_1_annotate_key=gene	side_1_gene_name=metL	side_1_gene_position=coding (288/2433 nt)	side_1_gene_product=bifunctional aspartate kinase II/homoserine dehydrogenase II	side_1_gene_strand=>	side_1_locus_tag=ECB_03826	side_2_annotate_key=gene	side_2_gene_name=metL	side_2_gene_position=coding (289/2433 nt)	side_2_gene_product=bifunctional aspartate kinase II/homoserine dehydrogenase II	side_2_gene_strand=>	side_2_locus_tag=ECB_03826	size_shift=-1475	size_shift_lower=-1483	size_shift_upper=-1469	total_pair_count=1003
DP	2202	.	REL606	4161339	-1	REL606	4271311	1	background_e_value=9.400e+01	candidate_discordant_count=28	concordant_count=2012.0	discordant_count=6	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0024	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2043	side_1_coverage=0.84	side_1_discordant_count=6	side_1_unpaired_count=754	side_2_annotate_key=gene	side_2_concordant_count=1981	side_2_coverage=0.82	side_2_discordant_count=6	side_2_unpaired_count=931
DP	2203	.	REL606	4180669	-1	REL606	4479947	-1	background_e_value=8.803e-56	candidate_discordant_count=50	concordant_count=2473.0	discordant_count=3	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2444	side_1_coverage=1.01	side_1_discordant_count=3	side_1_unpaired_count=575	side_2_annotate_key=gene	side_2_concordant_count=2502	side_2_coverage=1.03	side_2_discordant_count=3	side_2_unpaired_count=522
DP	2204	.	REL606	4183691	-1	REL606	4208790	1	background_e_value=1.510e+02	candidate_discordant_count=18	concordant_count=2438.0	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2524	side_1_coverage=1.04	side_1_discordant_count=5	side_1_unpaired_count=650	side_2_annotate_key=gene	side_2_concordant_count=2352	side_2_coverage=0.97	side_2_discordant_count=5	side_2_unpaired_count=654
DP	2205	.	REL606	4203954	-1	REL606	4221903	1	background_e_value=2.736e-06	candidate_discordant_count=13	concordant_count=2587.0	discordant_count=5	distinct_discordant_count=2	expected_concordant_count=2420.3	frequency=0.0008	frequency_lower=0.0001	frequency_upper=0.0024	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.00	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2092	side_1_coverage=0.86	side_1_discordant_count=5	side_1_gene_name=metH	side_1_gene_position=coding (1196/3684 nt)	side_1_gene_product=B12-dependent methionine synthase	side_1_gene_strand=>	side_1_locus_tag=ECB_03891	side_1_unpaired_count=579	side_2_annotate_key=gene	side_2_concordant_count=3082	side_2_coverage=1.27	side_2_discordant_count=5	side_2_gene_name=malG	side_2_gene_position=coding (546/891 nt)	side_2_gene_product=maltose transporter subunit	side_2_gene_strand=<	side_2_locus_tag=ECB_03904	side_2_unpaired_count=645
DP	2206	.	REL606	4214772	-1	REL606	4261066	1	background_e_value=1.334e-02	candidate_discordant_count=9	concordant_count=2061.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2063	side_1_coverage=0.85	side_1_discordant_count=1	side_1_unpaired_count=580	side_2_annotate_key=gene	side_2_concordant_count=2059	side_2_coverage=0.85	side_2_discordant_count=1	side_2_unpaired_count=558
DP	2207	.	REL606	4283202	-1	REL606	4296668	1	background_e_value=2.267e-04	candidate_discordant_count=11	concordant_count=2084.0	discordant_count=2	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0005	frequency_lower=0.0000	frequency_upper=0.0023	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2630	side_1_coverage=1.09	side_1_discordant_count=2	side_1_unpaired_count=469	side_2_annotate_key=gene	side_2_concordant_count=1538	side_2_coverage=0.64	side_2_discordant_count=2	side_2_unpaired_count=442
DP	2208	.	REL606	4323606	-1	REL606	4339777	1	background_e_value=2.267e-04	candidate_discordant_count=11	concordant_count=2553.0	discordant_count=5	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0019	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2186	side_1_coverage=0.90	side_1_discordant_count=5	side_1_unpaired_count=574	side_2_annotate_key=gene	side_2_concordant_count=2920	side_2_coverage=1.21	side_2_discordant_count=5	side_2_unpaired_count=616
DP	2209	.	REL606	4340011	-1	REL606	4387715	1	background_e_value=2.590e-05	candidate_discordant_count=12	concordant_count=2698.0	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0018	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=2849	side_1_coverage=1.18	side_1_discordant_count=1	side_1_unpaired_count=563	side_2_annotate_key=gene	side_2_concordant_count=2547	side_2_coverage=1.05	side_2_discordant_count=1	side_2_unpaired_count=577
DP	2210	.	REL606	4384909	-1	REL606	4449394	1	background_e_value=1.334e-02	candidate_discordant_count=9	concordant_count=2276.5	discordant_count=1	distinct_discordant_count=1	expected_concordant_count=2420.3	frequency=0.0004	frequency_lower=0.0000	frequency_upper=0.0021	neg_log10_discordance_p_value=0.1	new_junction_coverage=0.00	no_show=1	reject=DISCORDANT_PAIR_FREQUENCY,DISCORDANT_PAIR_SUPPORT	side_1_annotate_key=gene	side_1_concordant_count=1999	side_1_coverage=0.83	side_1_discordant_count=1	side_1_unpaired_count=530	side_2_annotate_key=gene	side_2_concordant_count=2554	side_2_coverage=1.06	side_2_discordant_count=1	side_2_unpaired_count=637
PD	2211	.	REL606	4415705	-1	REL606	4415706	1	ambiguous_pair_count=56	candidate_covering_count=1038	distinct_pair_count=377	frequency=0.9939	frequency_lower=0.9880	frequency_upper=0.9973	normal_pair_count=6	position_range=7	repeat_name=IS150	repeat_name_evidence=size	repeat_size_candidates=IS150	repeat_size_difference=35	score=82.3	seed_z_score=-55.21	shifted_pair_count=976	side_1_annotate_key=gene	side_1_gene_name=cycA	side_1_gene_position=coding (843/1413 nt)	side_1_gene_product=D-alanine/D-serine/glycine transporter	side_1_gene_strand=>	side_1_locus_tag=ECB_04080	side_2_annotate_key=gene	side_2_gene_name=cycA	side_2_gene_position=coding (844/1413 nt)	side_2_gene_product=D-alanine/D-serine/glycine transporter	side_2_gene_strand=>	side_2_locus_tag=ECB_04080	size_shift=-1478	size_shift_lower=-1486	size_shift_upper=-1476	total_pair_count=1038
PD	2212	.	REL606	4461682	-1	REL606	4461830	1	ambiguous_pair_count=3435	candidate_covering_count=2591	distinct_pair_count=5	frequency=0.1172	frequency_lower=0.0736	frequency_upper=0.1747	normal_pair_count=113	position_range=809	reject=PAIR_DISTANCE_FREQUENCY,PAIR_DISTANCE_SCORE	score=0.2	seed_z_score=12.26	shifted_pair_count=15	side_1_annotate_key=gene	side_1_gene_name=yjgD	side_1_gene_position=coding (78/417 nt)	side_1_gene_product=hypothetical protein	side_1_gene_strand=>	side_1_locus_tag=ECB_04121	side_2_annotate_key=gene	side_2_gene_name=yjgD	side_2_gene_position=coding (226/417 nt)	side_2_gene_product=hypothetical protein	side_2_gene_strand=>	side_2_locus_tag=ECB_04121	size_shift=147	size_shift_lower=143	size_shift_upper=152	total_pair_count=3563
DP	2213	.	REL606	4521584	-1	REL606	4561283	1	background_e_value=0.000e+00	candidate_discordant_count=1854	concordant_count=280.5	discordant_count=1854	distinct_discordant_count=650	expected_concordant_count=2420.3	frequency=0.6985	frequency_lower=0.6728	frequency_upper=0.7233	neg_log10_discordance_p_value=0.0	new_junction_coverage=0.27	side_1_annotate_key=gene	side_1_concordant_count=561	side_1_coverage=0.23	side_1_discordant_count=1854	side_1_gene_name=IS1	side_1_gene_position=noncoding (755/768 nt)	side_1_gene_product=repeat region	side_1_gene_strand=<	side_1_unpaired_count=812	side_2_annotate_key=gene	side_2_concordant_count=0	side_2_coverage=0.00	side_2_discordant_count=1854	side_2_gene_name=hsdR	side_2_gene_position=coding (3454/3513 nt)	side_2_gene_product=endonuclease R	side_2_gene_strand=<	side_2_locus_tag=ECB_04216	side_2_unpaired_count=645
PD	2214	.	REL606	4613019	-1	REL606	4613020	1	ambiguous_pair_count=46	candidate_covering_count=693	distinct_pair_count=270	frequency=0.9954	frequency_lower=0.9881	frequency_upper=0.9987	normal_pair_count=3	position_range=1	repeat_name=IS150	repeat_name_evidence=junction	repeat_size_difference=-49	score=53.5	seed_z_score=-45.08	shifted_pair_count=644	side_1_annotate_key=gene	side_1_gene_name=smp/serB	side_1_gene_position=intergenic (-16/-90)	side_1_gene_product=hypothetical protein/3-phosphoserine phosphatase	side_1_gene_strand=</>	side_1_locus_tag=ECB_04263/ECB_04264	side_2_annotate_key=gene	side_2_gene_name=smp/serB	side_2_gene_position=intergenic (-17/-89)	side_2_gene_product=hypothetical protein/3-phosphoserine phosphatase	side_2_gene_strand=</>	side_2_locus_tag=ECB_04263/ECB_04264	size_shift=-1394	size_shift_lower=-1429	size_shift_upper=-1376	total_pair_count=693
