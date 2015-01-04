As it turns out, the code that we will be optimizing is not at all straight forward.  
In this page, I will try to keep track and document findings and understandings regarding the relevant parts of the code. Hopefully it will assist us maintain a knowledgeable and will serve us well later on:  

### Structure of actual work:  

	bwa_cal_sa_reg_gap: //this function handles it's own stack
	

		For each p in sequences
		
			bwt_cal_width(bwt, p->len, p->seq, w); // Note:  p->seq is the actual sequence and it is 45 length, not 35. Results are in w (bwt_width_t). I think this might be CalculateD from the document

			p->aln =  bwt_match_gap(bwt, p->len, p->seq, w, p->len <= opt->seed_len? 0 : seed_w, &local_opt, &p->n_aln, stack); //Note seq is the reverse complement of the input read
			This is where the actual work is done. It is handling its own stack and looking for best match for eachs equency

### In the bwa_cal_sa_reg_gap function: 
Building the reverse complement of the input read:  

	for (j = 0; j < p->len; ++j)
		p->seq[j] = p->seq[j] > 3? 4 : 3 - p->seq[j]; 

	p->seq[j] = p->seq[j] > 3? 4 : 3 - p->seq[j];:

Will result:  

	0 -> 3
	1 -> 2
	2 -> 1
	3 -> 0
	4 -> 4


### Important Struct, gap_opt_t:

	typedef struct {
		int s_mm; //Mismatch penalty. BWA will not search for suboptimal hits with a score lower than (bestScore-misMsc). [3]
		int s_gapo;//Gap open penalty [11]
		int s_gape; //Gap extension penalty [4]
		int mode; // some kind of a binary flag. not sure for what. bit 24-31 are the barcode length (influenced by argin L N)
		int indel_end_skip; //Disallow an indel within INT bp towards the ends [5]
		int max_del_occ;//Disallow a long deletion within INT bp towards the 3’-end [16]
		int max_entries; //?? froma grgin m
		float fnr;    //the fraction of missing alignments given 2% uniform base error rate.  [0.04] (from argin n)
		int max_diff, //max edit difference between sequence and genome. if fnr is this will be -1 and 	the maximum edit distance is automatically chosen for different read lengths (from argin n)
		int max_gapo, //Maximum number of gap opens [1] (from argin o)
		int max_gape; ////Maximum number of gap extensions, -1 for k-difference mode (disallowing long gaps) [-1] (from argin e)
		int max_seed_diff;//Maximum edit distance in the seed [2]
		int seed_len; //Take the first INT subsequence as seed. If INT is larger than the query sequence, seeding will be disabled. For long reads, this option is typically ranged from 25 to 35 for ‘-k 2’. [inf]
		int n_threads;//Number of threads (multi-threading mode) [1] (from argin t)
		int max_top2; //Proceed with suboptimal alignments if there are no more than INT equally best hits. This option only affects paired-end mapping. Increasing this threshold helps to improve the pairing accuracy at the cost of speed, especially for short reads (~32bp). (from argin R) If N argument is used, will be set to 0x7fffffff; 
		int trim_qual;//Parameter for read trimming. BWA trims a read down to argmax_x{\sum_{i=x+1}^l(INT-q_i)} if q_l<INT where l is the original read length. [0]
	} gap_opt_t;

