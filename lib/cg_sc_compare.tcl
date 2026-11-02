proc sc_compare_getfiles {sampledir1} {
	set cellsfile1 [gzfile $sampledir1/sc_cellinfo_raw-*.tsv]
	set genefile1 [gzfile $sampledir1/sc_gene_counts_raw-*.tsv]
	set fgenefile1 [gzfile $sampledir1/sc_gene_counts_filtered-*.tsv]
	set isoformfile1 [gzfile $sampledir1/sc_isoform_counts_raw-*.tsv]
	set fisoformfile1 [gzfile $sampledir1/sc_isoform_counts_filtered-*.tsv]
#	if {![file exists $cellsfile1] || ![file exists $genefile1] || ![file exists $isoformfile1]} {
#		set cellsfile1 [gzfile $sampledir1/sc_cellinfo_filtered-*.tsv]
#		set genefile1 [gzfile $sampledir1/sc_gene_counts_filtered-*.tsv]
#		set isoformfile1 [gzfile $sampledir1/sc_isoform_counts_filtered-*.tsv]
#	}
	return [list $cellsfile1 $genefile1 $isoformfile1 $fgenefile1 $fisoformfile1]
}

proc sc_compare_job {args} {
	upvar job_logdir job_logdir
	set generefcommon {}
	set force 0
	set rootname {}
	set testfieldbase count
	set refname {}
	set name1 {}
	set name2 {}
	set idfields {}
	set title {}
	set countfield1 umicount
	set countfield2 umicount
	cg_options sc_compare args {
		-ref - -ref1 {set ref1 $value}
		-ref2 {set ref2 $value}
		-name1 {set name1 $value}
		-name2 {set name2 $value}
	} {resultdir sampledir1 sampledir2} 3 3 {
		compare 2 single cell results (experimental feature)
	}
	if {$name1 eq ""} {
		set name1 [file root [gzroot [file tail $sampledir1]]]
	}
	if {$name2 eq ""} {
		set name2 [file root [gzroot [file tail $sampledir2]]]
	}
	if {$rootname eq ""} {
		set rootname ${name1}_vs_$name2
	}
	if {![info exists ref2]} {
		set ref2 [get ref1 {}]
	}
	if {![info exists ref1]} {
		set ref1 [get ref2 {}]
	}
	mkdir $resultdir
	#
	set resultdir [file_absolute $resultdir]
	mkdir $resultdir
	set sampledir1 [file_absolute $sampledir1]
	set sampledir2 [file_absolute $sampledir2]
	foreach {cellsfile1 genefile1 isoformfile1 fgenefile1 fisoformfile1} [sc_compare_getfiles $sampledir1] break
	foreach {cellsfile2 genefile2 isoformfile2 fgenefile2 fisoformfile2} [sc_compare_getfiles $sampledir2] break

	# make data files
	# ---------------
	set cellcomparfile $resultdir/compar_umicounts_per_cell-$rootname.tsv
	job compar_umicounts_per_cell-$rootname -optional 1 -deps {
		$cellsfile1
		$cellsfile2
	} -targets {
		$resultdir/compar_umicounts_per_cell-$rootname.tsv
	} -vars {
		rootname cellsfile1 cellsfile2 resultdir cellcomparfile
	} -code {
		cg tsvjoin -idfields cell -default 0 \
			-pre1 test_ -pre2 ref_ \
			$cellsfile1 \
			$cellsfile2 \
			$cellcomparfile
	}
	set base compar_sc_genecount
#	set result $resultdir/$base-$rootname.tsv.zst
#	set genecountfield1 count-[file_rootname $file1]
#	set genecountfield2 $testfieldbase-[file_rootname $file2]
	set genecomparfile $resultdir/compar_sc_genecounts_per_cell_raw-$rootname.tsv.zst
	set fgenecomparfile $resultdir/compar_sc_genecounts_per_cell_filtered-$rootname.tsv.zst
	set selgenecomparfile $resultdir/selcompar_sc_genecounts_per_cell_raw-$rootname.tsv.zst
	set selfgenecomparfile $resultdir/selcompar_sc_genecounts_per_cell_filtered-$rootname.tsv.zst
	set generefcommon {}
	set reffield count
	set testfield count

	job ${base}_tsv-$rootname -optional 1 -deps {
		$genefile1 $genefile2
	} -targets {
		$genecomparfile
	} -vars {
		genecomparfile rootname generefcommon sampledir2 sampledir1 genefile1 genefile2 result reffield testfield png refname testname idfields
	} -code {
		set idfields [list_common {chromosome begin end strand gene geneid cell} [cg select -h $genefile1] [cg select -h $genefile2]]
		file delete $genecomparfile
		set tempgenecomparfile $genecomparfile.temp[gzext $genecomparfile]
#		set options {}
#		if {[llength $generefcommon]} {
#			lappend options -limit_geneids $generefcommon
#		}
		cg tsvjoin -idfields $idfields -default 0 \
			-pre1 test_ -pre2 ref_ \
			$genefile1 \
			$genefile2 \
			$tempgenecomparfile
		file rename -force $tempgenecomparfile $genecomparfile
	}
	job ${base}_filtered_tsv-$rootname -optional 1 -deps {
		$fgenefile1 $fgenefile2
	} -targets {
		$fgenecomparfile
	} -vars {
		fgenecomparfile rootname generefcommon sampledir2 sampledir1 fgenefile1 fgenefile2 result reffield testfield png refname testname idfields
	} -code {
		set idfields [list_common {chromosome begin end strand gene geneid cell} [cg select -h $fgenefile1] [cg select -h $fgenefile2]]
		file delete $fgenecomparfile
		set tempfgenecomparfile $fgenecomparfile.temp[gzext $fgenecomparfile]
		cg tsvjoin -idfields $idfields -default 0 \
			-pre1 test_ -pre2 ref_ \
			$fgenefile1 \
			$fgenefile2 \
			$tempfgenecomparfile
		file rename -force $tempfgenecomparfile $fgenecomparfile
	}

	job ${base}_seltsv-$rootname -optional 1 -deps {
		$genecomparfile
	} -targets {
		$selgenecomparfile
	} -vars {
		rootname generefcommon sampledir2 sampledir1 file1 file2 genecomparfile selgenecomparfile reffield testfield png refname testname base
	} -code {
		exec sw select -overwrite 1 \
			-q "\$ref_$reffield > 1 or \$test_$testfield > 1" \
			$genecomparfile $selgenecomparfile.temp.zst
		file rename -force $selgenecomparfile.temp.zst $selgenecomparfile
	}

	job ${base}_filtered_seltsv-$rootname -optional 1 -deps {
		$fgenecomparfile
	} -targets {
		$selfgenecomparfile
	} -vars {
		rootname generefcommon sampledir2 sampledir1 file1 file2 fgenecomparfile selfgenecomparfile reffield testfield png refname testname base
	} -code {
		exec sw select -overwrite 1 \
			-q "\$ref_$reffield > 1 or \$test_$testfield > 1" \
			$fgenecomparfile $selfgenecomparfile.temp.zst
		file rename -force $selfgenecomparfile.temp.zst $selfgenecomparfile
	}

# /home/peter/tmp/scywalker_test/scywalker_test	# umicount/cell plot
	# ------------------
	job plot-compar_umicounts_per_cell_raw-$rootname -optional 1 -deps {
		$resultdir/compar_umicounts_per_cell_raw-$rootname.tsv
	} -targets {
		$resultdir/compar_umicounts_per_cell_raw-$rootname.png
		$resultdir/compar_umicounts_per_cell_raw_log-$rootname.png
	} -vars {
		rootname testname title name1 name2 countfield1 countfield2
	} -code {
		set title "$rootname comparison UMI counts per cell"
		R -vars {dep target target2 title name1 name2} {
			library(ggplot2) ; library(ggpubr) ; library(scales)
			p=read.table(dep,sep='\t',header=T)
			# pf=p[p$is_cell == 1 | p$ref_filtered == 1,]
			ggplot(p, aes(x=ref_umicount, y=umicount)) + geom_point() +
				stat_cor(method="pearson",digits=3) +
				labs(
					x=paste0(name2," cell UMI count"),
					y=paste0(name1," cell UMI count"),
					title=title
				) +
				scale_x_continuous(labels = scales::comma) + scale_y_continuous(labels = scales::comma) +
				theme(
					plot.title = element_text(
						hjust = 0.5
					),
					panel.background = element_rect(colour = "black"),
				)
			ggsave(target)
			ggplot(p, aes(x=ref_umicount, y=umicount)) + geom_point() +
			     scale_x_log10(breaks = trans_breaks("log10", function(x) 10^x),
			              labels=label_comma()) +
			     scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x),
			              labels=label_comma()) +
			     annotation_logticks() +
			  labs(x=paste0(name2," cell umicount"),y=paste0(name1," cell umicount"))
			ggsave(target2)
		}
	}

	# gene level comparisons
	# ----------------------
	set genecomparfile $resultdir/compar_sc_genecounts_per_cell_raw-$rootname.tsv.zst
	set fgenecomparfile $resultdir/compar_sc_genecounts_per_cell_filtered-$rootname.tsv.zst
	set selgenecomparfile $resultdir/selcompar_sc_genecounts_per_cell_raw-$rootname.tsv.zst
	set selfgenecomparfile $resultdir/selcompar_sc_genecounts_per_cell_filtered-$rootname.tsv.zst

	foreach type {raw filtered} {
		set comparfile $resultdir/compar_sc_genecounts_per_cell_$type-$rootname.tsv.zst
		set selcomparfile $resultdir/selcompar_sc_genecounts_per_cell_$type-$rootname.tsv.zst
		job plot-${base}_png-$rootname -optional 1 -deps {
			$comparfile
			$selcomparfile
		} -targets {
			$resultdir/${base}-$rootname.png
			$resultdir/sel_${base}_stats-$rootname.tsv
		} -vars {
			type comparfile selcomparfile rootname generefcommon sampledir2 sampledir1 file1 file2 result reffield testfield png refname testname base title
		} -code {
			puts "writing png"
			set title "$rootname comparison gene counts per gene/cell ($type)"
			set selfile "cg zcat $selcomparfile"
			set refname ref_count
			set testname test_count
			R -vars {resultdir cellcomparfile comparfile selcomparfile selfile refname testname rootname base title} {
				library(ggplot2) ; library(ggpubr) ; library(scales)
				p=read.table(cellcomparfile,sep='\t',header=T,quote = "")
				# p=p[p$test_is_cell,]
				ctcell=cor.test(p$ref_umicount,p$test_umicount, method= "pearson")
				p=read.table(pipe(selfile), sep="\t",header=T,quote = "")
				ct=cor.test(p[[refname]],p[[testname]], method= "pearson")
				p1=subset(p,p[[refname]] > 1 | p[[testname]] > 1)
				ct1=cor.test(p1[[refname]],p1[[testname]], method= "pearson")
				# p2=subset(p,p[[refname]] > 2 | p[[testname]] > 2)
				# ct2=cor.test(p2[[refname]],p2[[testname]], method= "pearson")
				# p2e=subset(p,p[[refname]] >= 2 | p[[testname]] >= 2)
				# ct2e=cor.test(p2e[[refname]],p2e[[testname]], method= "pearson")
				sink(paste0(resultdir,"/sel_",base,"_stats-",rootname,".tsv"))
				cat("key","\t","value\n",sep="")
				cat("cor_method","\t",ct$method,"\n",sep="")
				cat("cell_cor_coefficient","\t",ctcell$estimate,"\n",sep="")
				cat("cell_cor_pvalue","\t",ctcell$p.value,"\n",sep="")
				cat("cell_cor_df","\t",ctcell$parameter,"\n",sep="")
				cat("cell_conf_int","\t",ctcell$conf.int,"\n",sep="")
				cat("gene_cor_coefficient","\t",ct$estimate,"\n",sep="")
				cat("gene_cor_pvalue","\t",ct$p.value,"\n",sep="")
				cat("gene_cor_df","\t",ct$parameter,"\n",sep="")
				cat("gene_conf_int","\t",ct$conf.int,"\n",sep="")
				# cat("gene_l2cor_coefficient","\t",ct2$estimate,"\n",sep="")
				# cat("gene_l2cor_pvalue","\t",ct2$p.value,"\n",sep="")
				# cat("gene_l2cor_df","\t",ct2$parameter,"\n",sep="")
				# cat("gene_l2cor_conf_int","\t",ct2$conf.int,"\n",sep="")
				sink()
				ggplot(p, aes(x=.data[[refname]], y=.data[[testname]])) +
					geom_point() +
					stat_cor(method="pearson",digits=3) + 
					labs(
						x=paste0(toupper(refname)," gene/cell UMI count"),
						y=paste0(toupper(testname)," scywalker gene/cell UMI count"),
						title=title
					) +
					scale_x_continuous(labels = scales::comma) + scale_y_continuous(labels = scales::comma) +
					theme(
						plot.title = element_text(
							hjust = 0.5
						),
						panel.background = element_rect(colour = "black"),
					)
				ggsave(paste0(resultdir,"/",base,"-",rootname,".png"))
				# ggplot(p2, aes(x=.data[[refname]], y=.data[[testname]])) + geom_point() +
				# 	stat_cor(method="pearson") + labs(x=paste0(refname," per cell/gene umi count"),y=paste0(testname," per cell/gene umi count")) +
				# 	scale_x_continuous(labels = scales::comma) + scale_y_continuous(labels = scales::comma)
				# ggsave(paste0(resultdir,"/limit2_",base,"-",rootname,".png"))
				ggplot(p, aes(x=.data[[refname]], y=.data[[testname]])) + geom_point() +
					labs(x=paste0(refname," per cell/gene umi count"),y=paste0(testname," per cell/gene umi count")) +
					scale_x_log10(breaks = trans_breaks("log10", function(x) 10^x), labels=label_comma()) +
					scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x), labels=label_comma()) +
					annotation_logticks()
				ggsave(paste0(resultdir,"/",base,"_log-",rootname,".png"))
			}
		}
	}

	# info
	# ----
	job sc_info-$rootname -optional 1 -deps {
		$cellcomparfile
		$genecomparfile
	} -targets {
		$resultdir/sc_info-$rootname.tsv
	} -vars {
		rootname generefcommon sampledir2 sampledir1 file1 file2 cellcomparfile genecomparfile
	} -code {
		set file [gzfile $sampledir1/reports/report_fastq_fw-*.tsv]
		if {[file exists $file]} {
			set totalreads [lindex [exec grep fw_numreads $file] end]
		} else {
			set totalreads NA
		}
		if {[file exists $cellsfile1]} {
			set cellbarcodedreads [lindex [cg select -g all -gc sum(readcount) $cellsfile1] end]
			set pctcellbarcoded [formatnum [expr {100.0*$cellbarcodedreads/$totalreads}]]
		} else {
			set cellbarcodedreads NA
			set pctcellbarcoded NA
		}
		if {[file exists $genefile1]} {
			set temp [cg select -g all -gc sum(count) $genefile1]
			set rawgenecountreads [lindex $temp end]
			set pctrawgenecountreads [formatnum [expr {100.0*$rawgenecountreads/$totalreads}]]
		} else {
			set rawgenecountreads NA
			set pctrawgenecountreads NA
		}
		if {[file exists $fgenefile1]} {
			set temp [cg select -g all -gc sum(count) $fgenefile1]
			set filteredgenecountreads [lindex $temp end]
			set pctfilteredgenecountreads [formatnum [expr {100.0*$filteredgenecountreads/$totalreads}]]
		} else {
			set filteredgenecountreads NA
			set pctfilteredgenecountreads NA
		}
		set nrcells [lindex [cg select -g cell $genefile1 | cg select -g all ] end]
		unset -nocomplain a
		set file [gzfile $resultdir/sel_compar_sc_genecount_stats-*.tsv]
		array set a [split [string trim [file_read $file]] \t\n]
		puts "totalreads: $totalreads"
		puts "cellbarcodedreads: $cellbarcodedreads ($pctcellbarcoded%)"
		puts "filteredgenecountreads: $filteredgenecountreads ($pctfilteredgenecountreads%)"
		puts "nrcells: $nrcells"
		puts "correlation (cell level): $a(cell_cor_coefficient)"
		puts "correlation (gene level): $a(gene_cor_coefficient)"

		# puts "correlation (limit 2): $a(gene_l2cor_coefficient)"
		set result [join {
			sample totalreads cellbarcodedreads cellbarcodedreads_pct
			rawgenecountreads rawgenecountreads_pct filteredgenecountreads filteredgenecountreads_pct 
			nrcells
			cell_cor_coefficient cell_cor_df cell_cor_pvalue
			gene_cor_coefficient gene_cor_df gene_cor_pvalue gene_l2cor_coefficient gene_l2cor_df gene_l2cor_pvalue
		} \t]\n
		append result [join [list \
			$rootname $totalreads $cellbarcodedreads $pctcellbarcoded \
			$rawgenecountreads $pctrawgenecountreads $filteredgenecountreads $pctfilteredgenecountreads \
			$nrcells \
			$a(cell_cor_coefficient) $a(cell_cor_df) $a(cell_cor_pvalue) \
			$a(gene_cor_coefficient) $a(gene_cor_df) $a(gene_cor_pvalue) \
		] \t]\n
		file_write sc_info-$rootname.tsv $result
	}

	


}

proc cg_sc_compare {args} {
	set args [job_init {*}$args]
	sc_compare_job {*}$args
	job_wait
}


