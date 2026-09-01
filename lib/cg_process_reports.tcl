#set bamroot hlongshot-sminimap2_splice-rr_NA05_055_v4.0.11+f1071ce_189859_hg38s
#set dir /work/rr/ontr/hg38s/exp157484-hg38s-cDNA-ONT-pilot-FUS/samples/rr_NA05_055_v4.0.11+f1071ce_189859_hg38s/reports
#set option unaligned
#
#set bamfile /work/rr/ontr/hg38s/exp157484-hg38s-cDNA-ONT-pilot-FUS/samples/rr_NA05_055_v4.0.11+f1071ce_189859_hg38s/map-hlongshot-sminimap2_splice-rr_NA05_055_v4.0.11+f1071ce_189859_hg38s.bam
#set target $sampledir/reports/samstats-$bamroot.stats.zst
#set target2 $sampledir/reports/report_samstats_summary-$bamroot.tsv.zst
#
proc reports_samstats {bamfile {option {}} {resultdir {}} {threads 1}} {
	upvar job_logdir job_logdir
	set bamroot [file root [file tail [gzroot $bamfile]]]
	regsub ^map- $bamroot {} bamroot
	if {$resultdir eq ""} {
		set resultdir [file dir $bamfile]/reports
	}
	if {![file exists $resultdir]} {file mkdir $resultdir}
	set dep $bamfile
	set target $resultdir/${option}samstats-$bamroot.stats.zst
	set target2 $resultdir/report_${option}samstats_summary-$bamroot.tsv.zst
	set targets [list $target $target2]
	set sections {
		{FFQ {} {First fragment qualities}}
		{LFQ {} {Last fragment qualities}}
		{GCF {gc_pct	count} {GC content of first fragments}}
		{GCL {gc_pct	count} {GC content of last fragments}}
		{GCC {cycle A_pct C_pxt G_pct T_pct N_pct O_pct} {ACGT content per cycle}}
		{GCT {cycle A_pct C_pxt G_pct T_pct} {ACGT content per cycle, read oriented}}
		{FBC {cycle A_pct C_pxt G_pct T_pct N_pct O_pct} {ACGT content per cycle for first fragments only}}
		{FTC {numA numC numG numT numN} {ACGT raw counters for first fragments}}
		{LBC {cycle A_pct C_pxt G_pct T_pct N_pct O_pct} {ACGT content per cycle for last fragments only}}
		{LTC {numA numC numG numT numN} {ACGT raw counters for last fragments}}
		{IS {insert_size pairs_total inward_oriented_pairs outward_oriented_pairs other_pairs} {Insert sizes}}
		{RL {read_length count} {Read lengths}}
		{FRL {read_length count} {Read lengths for first fragments only}}
		{LRL {read_length count} {Read lengths for last fragments only}}
		{ID {length number_of_insertions number_of_deletions} {Indel size distribution}}
		{IC {cycle number_of_insertions_fwd number_of_insertions_fwd_rev number_of_deletions_fwd number_of_deletions_rev} {Indels per cycle}}
		{COV {range start count} {Coverage (depth) distribution}}
		{GCD {GC_pct unique_sequence_percentiles depth_percentile_10 depth_percentile_25 depth_percentile_50 depth_percentile_75 depth_percentile_90} {GC-depth}}
	}
	foreach section [list_subindex $sections 0] {
		lappend targets $resultdir/${option}samstats_${section}-$bamroot.tsv.zst
	}
	lappend targets $resultdir/${option}samstats_FFQs-$bamroot.tsv.zst
	lappend targets $resultdir/${option}samstats_LFQs-$bamroot.tsv.zst
	if {$option eq ""} {set cores $threads} else {set cores 1}
	job [job_relfile2name reports_${option}samstats- $bamfile] -time 6:00:00 -cores $cores -deps {
		$dep
	} -targets $targets -vars {
		bamroot sections option threads
	} -code {
		list_foreach {key fields descr} $sections {
			set sectionsa($key) $fields
			set sectionsdescra($key) $descr
		}
		set reportsdir [file dir $target]
		if {![file exists $target]} {
			putslog "Making $target"
			analysisinfo_write $dep $target ${option}samstats_tool samtools ${option}samstats_version [version samtools]
			if {$option ni {{} unaligned aligned}} {
				error "unknown option $option"
			}
			if {[catch {
				if {$option eq ""} {
					exec samtools stats -@ $threads $dep > $target.temp 2> $target.err
				} elseif {$option eq "unaligned"} {
					exec samtools view -b -u -f 4 $dep | samtools stats > $target.temp 2> $target.err
				} elseif {$option eq "aligned"} {
					exec samtools view -b -u -F 4 $dep | samtools stats > $target.temp 2> $target.err
				}
			} m]} {
				if {$::errorCode ne "NONE"} {
					dict unset opt -level
					set errorInfo " error while executing\n$args\nerror output in $target.err"
					return -code $error -errorcode $::errorCode -errorinfo $errorInfo $msg
				} else {
					puts stderr " warnings while executing\n$args\nwarning output in $target.err"
				}
			} else {
				if {[file size $target.err]} {
					puts stderr " warnings while executing\n$args\nwarning output in $target.err"
				} else {
					file delete $target.err
				}
			}
			cg zst $target.temp
			file rename -force -- $target.temp.zst $target
		}
		putslog "Making $target2"
		catch {close $f} ; catch {close $o}
		set f [gzopen $target]
		set curtarget $target2
		set o [wgzopen $target2.temp.zst w]
		puts $o [join {sample source parameter value} \t]
		# do SN (summary)
		while {[gets $f line] != -1} {
			if {[regexp ^SN $line]} break
		}
		if {$option ne ""} {set aoption ${option}_} else {set aoption ""}
		while 1 {
			if {[regexp {^#} $line]} break
			set line [split $line \t]
			foreach {key parameter value} $line break
			if {$key ne "SN"} break
			set parameter [string_change [string trim $parameter] {{ } _ : {} \( {} \) {} % pct}]
			puts $o "$bamroot\t${option}samstats_summary\t${aoption}$parameter\t$value"
			if {[gets $f line] == -1} break
		}
		putslog "Making rest of samstats"
		# do rest
		while 1 {
			if {[regexp {^#} $line]} {
				gzclose $o
				file rename -force -- $curtarget.temp.zst $curtarget
				if {![regexp {grep \^([A-Z]+)} $line temp key]} {
					error "$target not expected format; could not extract key from: $line"
				}
				set curtarget $reportsdir/${option}samstats_${key}-$bamroot.tsv.zst
				set o [wgzopen $curtarget.temp.zst w]
				puts $o $line
				if {[gets $f line] == -1} break
				if {[regexp {^#} $line]} {
					if {[regexp {grep \^([A-Z]+)} $line temp key]} continue
					puts $o $line
				}
				if {[string range $key 0 2] in "BCC CRC OXC RXC"} {
					set sectionsa($key) {cycle A_pct C_pxt G_pct T_pct N_pct O_pct}
				}
				if {[string range $key 0 2] in "FFQ LFQ QTQ CYQ BZQ QXQ"} {
					if {[gets $f line] == -1} break
					if {[regexp {^#} $line]} continue
					set header [list cycle]
					set len [expr {[llength [split $line \t]] - 2}]
					for {set i 0} {$i < $len} {incr i} {
						lappend header q$i
					}
					puts $o [join $header \t]
				} else {
					if {[regexp {^#} $line]} continue
					if {[info exists sectionsa($key)]} {
						set header $sectionsa($key)
					} else {
						set header {{# unknown header}}
					}
					puts $o [join $header \t]
				}
			}
			set line [split $line \t]
			puts $o [join [lrange $line 1 end] \t]
			if {[gets $f line] == -1} break
		}
		gzclose $o
		close $f
		file rename -force -- $curtarget.temp.zst $curtarget
		foreach key {FFQ LFQ} {
			set f [gzopen $reportsdir/${option}samstats_${key}-$bamroot.tsv.zst]
			set header [tsv_open $f]
			if {[eof $f]} {
				file_write $reportsdir/${option}samstats_${key}s-$bamroot.tsv.zst {}
				continue
			}
			unset -nocomplain a
			foreach el $header {
				set a($el) 0.0
			}
			while {[gets $f line] != -1} {
				foreach v [split $line \t] q $header {
					set a($q) [expr {$a($q) + $v}]
				}
			}
			close $f
			set o [wgzopen $reportsdir/${option}samstats_${key}s-$bamroot.tsv.temp.zst]
			puts $o quality\tcount
			foreach el [lrange $header 1 end] {
				regsub q $el {} x
				puts $o $x\t$a($el)
			}
			gzclose $o
			file rename -force $reportsdir/${option}samstats_${key}s-$bamroot.tsv.temp.zst $reportsdir/${option}samstats_${key}s-$bamroot.tsv.zst
		}
		foreach file [lrange $targets 2 end] {
			if {![file exists $file]} {file_write $file ""}
		}
	}
}

proc reports_singlecell {sampledir} {
	set sample [file tail $sampledir]
	set rootname $sample
	set fastq_fw [gzfile $sampledir/reports/report_fastq_fw-*$sample.tsv]
	if {[file exists $fastq_fw]} {
		set total_reads [lindex [exec grep fw_numreads $fastq_fw] end]
	} else {
		set total_reads NA
	}
	set countfile [gzfile $sampledir/mergedbarcodes.tsv.zst]
	if {[file exists $countfile]} {
		set temp [cg select -f {{group=if($whitelist == 1,"valid",$barcode eq "","nobc","invalid")}} -g group -gc sum(count),sum(umicount) $countfile]
		set validreads 0
		set validumis 0
		set invalidreads 0
		set invalidumis 0
		set nobcreads 0
		set nobcumis 0
		foreach line [split [string trim $temp] \n] {
			foreach {group sum_count sum_umicount} [split $line \t] break
			if {$group eq "valid"} {
				set validreads $sum_count
				set validumis $sum_umicount
			} elseif {$group eq "invalid"} {
				set invalidreads $sum_count
				set invalidumis $sum_umicount
			} elseif {$group eq "nobc"} {
				set nobcreads $sum_count
				set nobcumis $sum_umicount
			}
		}
		set barcoded_reads [expr {$invalidreads + $validreads}]
		set pct_barcoded_reads [formatnum [expr {100.0*$barcoded_reads/$total_reads}]]
		set validbarcoded_reads $validreads
		set pct_validbarcoded_reads [formatnum [expr {100.0*$validbarcoded_reads/$total_reads}]]
		set total_umis [expr {$invalidumis + $validumis + $nobcreads}]
		set barcoded_umis [expr {$invalidumis + $validumis}]
		set pct_barcoded_umis [formatnum [expr {100.0*$barcoded_umis/$total_umis}]]
		set validbarcoded_umis $validumis
		set pct_validbarcoded_umis [formatnum [expr {100.0*$validbarcoded_umis/$total_umis}]]
	} else {
		set countfile [gzfile $sampledir/sc_gene_counts_raw-*$rootname.tsv]
		set barcoded_reads NA
		set pct_barcoded_reads NA
		set validbarcoded_reads NA
		set pct_validbarcoded_reads NA
		set total_umis NA
		set barcoded_umis NA
		set pct_barcoded_umis NA
		set validbarcoded_umis NA
		set pct_validbarcoded_umis NA
	}
	set countfile [gzfile $sampledir/sc_gene_counts_raw-*$rootname.tsv]
	if {[file exists $countfile]} {
		set temp [cg select -g all -gc sum(count) $countfile]
		set rawgenecount [lindex $temp end]
		if {$total_umis ni "0 NA"} {
			set pct_rawgenecount [formatnum [expr {100.0*$rawgenecount/$total_umis}]]
		} else {
			set pct_rawgenecount NA
		}
	} else {
		set rawgenecount NA
		set pct_rawgenecount NA
	}
	set countsfile [gzfile $sampledir/sc_gene_counts_filtered-*$rootname.tsv]
	if {[file exists $countsfile]} {
		set temp [cg select -g all -gc sum(count) $countsfile]
		set filteredgenecount [lindex $temp end]
		if {$total_umis ni "0 NA"} {
			set pct_filteredgenecount [formatnum [expr {100.0*$filteredgenecount/$total_umis}]]
		} else {
			set pct_filteredgenecount NA
		}
		set genes_percell [cg select -optim memory -g {cell * gene *} $countsfile | cg select -g cell]
		set temp [lrange [list_subindex [split $genes_percell \n] 1] 1 end]
		set mean_genes_percell [lmath_average $temp]
		set mediangenes [median $temp]
	} else {
		set filteredgenecount NA
		set pct_filteredgenecount NA
		set mean_genes_percell NA
		set mediangenes NA
	}
	set countsfile [gzfile $sampledir/sc_isoform_counts_filtered-*$rootname.tsv]
	if {[file exists $countsfile]} {
		set temp [cg select -g all -gc sum(counts_weighed) $countsfile]
		set filteredisoformcount [lindex $temp end]
		if {$total_umis ni "0 NA"} {
			set pct_filteredisoformcount [formatnum [expr {100.0*$filteredisoformcount/$total_umis}]]
		} else {
			set pct_filteredisoformcount NA
		}
		set isoforms_percell [cg select -optim memory -g {cell * transcript *} $countsfile | cg select -g cell]
		set temp [lrange [list_subindex [split $isoforms_percell \n] 1] 1 end]
		set mean_isoforms_percell [lmath_average $temp]
		set median_isoforms_percell [median $temp]
	} else {
		set filteredisoformcount NA
		set pct_filteredisoformcount NA
		set mean_isoforms_percell NA
		set median_isoforms_percell NA
	}
	set countsfile [gzfile $sampledir/sc_cellinfo_filtered-*$rootname.tsv sc_cellinfo_filtered-*.tsv]
	if {[file exists $countsfile]} {
		set readcounts [cg select -sh /dev/null -q {$is_cell} -f readcount $countsfile]
		set mean_readcounts [lmath_average $readcounts]
		set median_readcounts [median $readcounts]
	} else {
		set mean_readcounts NA
		set median_readcounts NA
	}
	#
	set countsfile [gzfile $sampledir/sc_gene_counts_filtered-*$rootname.tsv sc_gene_counts_filtered-*.tsv]
	set nrcells [lindex [cg select -g cell $countsfile | cg select -g all ] end]
	# write file
	set o [open $sampledir/reports/report_singlecell-$sample.tsv w]
	puts $o [join {sample source parameter value} \t]
	puts $o [join [list $sample genomecomb sc_total_reads $total_reads] \t]
	puts $o [join [list $sample genomecomb sc_barcoded_reads $barcoded_reads] \t]
	puts $o [join [list $sample genomecomb sc_pct_barcoded_reads $pct_barcoded_reads] \t]
	puts $o [join [list $sample genomecomb sc_validbarcoded_reads $validbarcoded_reads] \t]
	puts $o [join [list $sample genomecomb sc_pct_validbarcoded_reads $pct_validbarcoded_reads] \t]
	puts $o [join [list $sample genomecomb sc_total_umis $total_umis] \t]
	puts $o [join [list $sample genomecomb sc_barcoded_umis $barcoded_umis] \t]
	puts $o [join [list $sample genomecomb sc_pct_barcoded_umis $pct_barcoded_umis] \t]
	puts $o [join [list $sample genomecomb sc_validbarcoded_umis $validbarcoded_umis] \t]
	puts $o [join [list $sample genomecomb sc_pct_validbarcoded_umis $pct_validbarcoded_umis] \t]
	puts $o [join [list $sample genomecomb sc_rawgenecount $rawgenecount] \t]
	puts $o [join [list $sample genomecomb sc_pct_rawgenecount $pct_rawgenecount] \t]
	puts $o [join [list $sample genomecomb sc_filteredgenecount $filteredgenecount] \t]
	puts $o [join [list $sample genomecomb sc_pct_filteredgenecount $pct_filteredgenecount] \t]
	puts $o [join [list $sample genomecomb sc_filteredisoformcount $filteredisoformcount] \t]
	puts $o [join [list $sample genomecomb sc_pct_filteredisoformcount $pct_filteredisoformcount] \t]
	puts $o [join [list $sample genomecomb sc_nrcells $nrcells] \t]
	puts $o [join [list $sample genomecomb sc_mean_readcounts $mean_readcounts] \t]
	puts $o [join [list $sample genomecomb sc_median_readcounts $median_readcounts] \t]
	puts $o [join [list $sample genomecomb sc_mean_genes_percell $mean_genes_percell] \t]
	puts $o [join [list $sample genomecomb sc_median_genes_percell $mediangenes] \t]
	puts $o [join [list $sample genomecomb sc_mean_isoforms_percell $mean_isoforms_percell] \t]
	puts $o [join [list $sample genomecomb sc_median_isoforms_percell $median_isoforms_percell] \t]
	close $o
	set o [open $sampledir/reports/report_singlecell-cellgrouping-$sample.tsv w]
	puts $o [join {sample source parameter group value} \t]
	foreach groupfile [gzfiles $sampledir/sc_group-*.tsv] {
		set data [string trim [cg select -g group $groupfile | cg select -sh /dev/null]]
		set root [join [lrange [split [file_rootname $groupfile] -] 0 end-1] -]
		foreach {type count} [split $data \n\t] {
			puts $o [join [list $sample $root sc_nrcells $type $count] \t]
		}
	}
	close $o
	set o [open $sampledir/reports/singlecell-pseudobulk_isoforms-$sample.tsv w]
	puts $o [join {sample source group nrisoforms count} \t]
	foreach pbfile [gzfiles $sampledir/pb_isoform_counts-*.tsv] {
		set data [cg long $pbfile \
			| cg select -q {$counts_weighed > 0} \
			| cg select -g {sample * gene *} \
			| cg select -g {sample * count *} \
		]
		set root [join [lrange [split [file_rootname $pbfile] -] 0 end-1] -]
		foreach line [lrange [split $data \n] 1 end] {
			foreach {lsample nrisoforms count} [split $line \t] break
			set group [lindex [split $lsample -] 0]
			set lsample [lindex [split $lsample -] end]
			puts $o [join [list $lsample $root $group $nrisoforms $count] \t]
		}
	}
	close $o
	set countfile [gzfile $sampledir/read_assignments-isoquant_sc-*$sample.tsv $sampledir/read_assignments-isoquant_sc*-$sample.tsv]
	cg select -overwrite 1 -q {
		$umicount ne ""
	} -f {
		{rcovered_pct=round($covered_pct)}
		{ccount=if($ambiguity <= 1,if($umicount <= 1,1,1.0/$umicount),1.0/($ambiguity * $umicount))}
	} -g rcovered_pct -gc sum(ccount) $countfile $sampledir/reports/singlecell-isoform_pctcovered-$sample.tsv.temp
	file rename -force $sampledir/reports/singlecell-isoform_pctcovered-$sample.tsv.temp $sampledir/reports/singlecell-isoform_pctcovered-$sample.tsv
}

proc reports_expand {reports} {
	set allreports {fastqstats fastqc flagstat_reads samstats alignedsamstats unalignedsamstats histodepth hsmetrics vars covered histo predictgender somalier singlecell}
	set basicreports {fastqstats fastqc flagstat_reads samstats histodepth hsmetrics vars covered histo predictgender somalier}
	if {$reports eq "all"} {
		set reports $allreports
	} elseif {[string index $reports 0] eq "-"} {
		set reports [list_lremove $allreports [string range $reports 1 end]]
	} elseif {"basic" in $reports} {
		set pos [lsearch $reports all]
		set reports [list_remdup [lreplace $reports $pos $pos {*}$basicreports]]
	} else {
		return $reports
	}
}

proc process_reports_job {args} {
	set cmdline [clean_cmdline cg process_reports {*}$args]
	set reports basic
	set dbdir {}
	set resultbamfile {}
	set paired 1
	set depth_histo_max 1000
	set threads 1
	cg_options process_reports args {
		-dbdir {
			set dbdir $value
		}
		-r - -reports {
			set reports $value
		}
		-paired {
			set paired $value
		}
		-depth_histo_max {
			set depth_histo_max $value
		}
		-resultbamfile {
			set resultbamfile [file_absolute $value]
		}
		-threads {
			set threads $value
		}
	} {sampledir dbdir reports} 1 3 {
		Calculates a number of statistics on a sample in the reports subdir
	}
	set dbdir [dbdir $dbdir]
	set sampledir [file_absolute $sampledir]
	set sample [file tail $sampledir]
	set_job_logdir $sampledir/log_jobs
	set ref [dbdir_ref $dbdir]
	set reports [reports_expand $reports]
	# find regionfile indicating target of sequencing (used by hsmetrics, histodepth, vars, so needs to be here)
	set targetfile [targetfile_job $sampledir $dbdir]
	# logfile
	job_logfile $sampledir/process_reports_$sample $sampledir $cmdline \
		{*}[versions dbdir fastq-stats samtools gnusort8 zst os]
	# start
	# get bamfiles; do not include hlongshot- ones if source exists (are the same anyway except one tag that is not used here)
	unset -nocomplain a
	foreach file [bsort [jobglob $sampledir/*.bam $sampledir/*.cram]] {
		set a([file tail $file]) $file
	}
	set bamfiles {}
	foreach file [array names a] {
		if {[regexp ^map-hlongshot- $file]} {
			regsub ^map-hlongshot- $file map- temp
			if {[info exists a($temp)]} continue
		}
		lappend bamfiles $a($file)
	}
	if {$resultbamfile eq ""} {
		set bamfiles [bsort $bamfiles]
		set resultbamfile [lindex $bamfiles end]
	} else {
		list_addnew bamfiles $resultbamfile
	}
	set ampliconsfile [ampliconsfile $sampledir $ref]
	file mkdir $sampledir/reports
	foreach bamfile $bamfiles {
		set bamroot [file root [file tail [gzroot $bamfile]]]
		regsub ^map- $bamroot {} bamroot
		if {[inlist $reports flagstat_alignments]} {
			set dep $bamfile
			set target $sampledir/reports/flagstat_alignments-$bamroot.flagstat
			set target2 $sampledir/reports/report_flagstat_alignments-$bamroot.tsv
			job [job_relfile2name reports_flagstat_alignments- $bamfile] -time 5:00:00 -cores $threads -deps {
				$dep
			} -targets {
				$target $target2
			} -vars {
				bamroot threads
			} -code {
				analysisinfo_write $dep $target flagstat_tool samtools flagstat_version [version samtools]
				catch_exec samtools flagstat -@ $threads $dep > $target.temp
				file rename -force -- $target.temp $target
				set o [open $target2.temp w]
				puts $o [join {sample source parameter value value_qcfail} \t]
				set f [open $target]
				while {[gets $f line] != -1} {
					if {![regexp {^([0-9]+) \+ ([0-9]+) ([^()]*)} $line temp value value_qcfail parameter]} continue
					puts $o "$bamroot\tflagstat_alignments\t[string trim $parameter]\t$value\t$value_qcfail"
				}
				close $f
				close $o
				file rename -force -- $target2.temp $target2
			}
		}
		if {[inlist $reports alignedsamstats]} {
			reports_samstats $bamfile aligned $sampledir/reports $threads
		}
		if {[inlist $reports unalignedsamstats]} {
			reports_samstats $bamfile unaligned $sampledir/reports
		}
		if {[inlist $reports samstats]} {
			reports_samstats $bamfile {} $sampledir/reports
		}
		if {[inlist $reports flagstat_reads]} {
			set dep $bamfile
			set target $sampledir/reports/flagstat_reads-$bamroot.flagstat
			set target2 $sampledir/reports/report_flagstat_reads-$bamroot.tsv
			job [job_relfile2name reports_flagstat_reads- $bamfile] -time 5:00:00 -deps {
				$dep
			} -targets {
				$target $target2
			} -vars {bamroot} -code {
				analysisinfo_write $dep $target flagstat_tool samtools flagstat_version [version samtools]
				if {[catch {
					catch_exec samtools view --no-PG -F 256 -h -b $dep | samtools flagstat - > $target.temp
				} msg]} {
					if {$msg ne "\[bam_header_read\] EOF marker is absent. The input is probably truncated."} {error $msg}
				}
				file rename -force $target.temp $target
				set o [open $target2.temp w]
				puts $o [join {sample source parameter value value_qcfail} \t]
				set f [open $target]
				while {[gets $f line] != -1} {
					if {![regexp {^([0-9]+) \+ ([0-9]+) ([^()]*)} $line temp value value_qcfail parameter]} continue
					puts $o "$bamroot\tflagstat_reads\t[string trim $parameter]\t$value\t$value_qcfail"
				}
				close $f
				close $o
				file rename -force -- $target2.temp $target2
			}
		}
		if {[inlist $reports hsmetrics] && [jobfileexists $targetfile]} {
			set dep1 $bamfile
			set dep2 $targetfile
			set dep3 $bamfile.[indexext $bamfile]
			set target $sampledir/reports/hsmetrics-$bamroot.hsmetrics
			set target2 $sampledir/reports/report_hsmetrics-$bamroot.tsv
			job [job_relfile2name reports_hsmetrics- $bamfile] -optional 1 -deps {
				$dep1 $dep2 $dep3
			} -targets {
				$target $target2
			} -vars {
				bamroot bamfile targetfile dbdir
			} -code {
				analysisinfo_write $dep $target hsmetrics_tool picard hsmetrics_version [version picard]
				cg_hsmetrics -refseq $dbdir --sample $bamroot $dep1 $dep2 $target
				set f [open $target]
				set header [tsv_open $f]
				set data [split [gets $f] \t]
				close $f
				set target2temp [filetemp $target2]
				set o [open $target2temp w]
				puts $o [join {sample source parameter value} \t]
				foreach key [lrange $header 1 end] value [lrange $data 1 end] {
					puts $o "$bamroot\thsmetrics\t$key\t$value"
				}
				close $o
				file rename -force -- $target2temp $target2
			}
		}
		if {[inlist $reports histodepth]} {
			set dep1 $bamfile
			set dep2 $targetfile
			set target $sampledir/reports/histodepth-$bamroot.tsv
			set target2 $sampledir/reports/report_histodepth-$bamroot.tsv
			set indexext [indexext $bamfile]
			job [job_relfile2name reports_histodepth- $bamfile] -optional 1 -time 5:00:00 -deps {
				$dep1 ($dep2) $dep1.$indexext
			} -targets {
				$target $target2
			} -vars {
				bamroot bamfile depth_histo_max
			} -code {
				analysisinfo_write $dep $target histodepth_tool genomecomb histodepth_version [version genomecomb]
				set targettemp [filetemp $target]
				if {![file exists $dep2]} {
					set targetfile {}
					set tottarget 0
				} else {
					set targetfile $dep2
					set tottarget [lindex [cg covered $targetfile] end]
				}
				cg depth_histo -max $depth_histo_max -q 0 -Q 0 $dep1 $targetfile > $targettemp
				file rename -force -- $targettemp $target
				set c [split [string trim [file_read $target]] \n]
				set header [split [list_shift c] \t]
				if {$header ne "depth ontarget offtarget"} {
					error "$target has wrong format (should have fields: depth ontarget offtarget)"
				}
				set c [list_reverse $c]
				set totontarget 0
				set totofftarget 0
				set result {}
				foreach line $c {
					foreach {depth ontarget offtarget} [split $line \t] break
					incr totontarget $ontarget
					incr totofftarget $offtarget
					if {$depth in {30 20 10 2 1}} {
						if {$tottarget} {
							lappend result "$bamroot\thistodepth\tontarget_bases_${depth}X\t$totontarget"
							lappend result "$bamroot\thistodepth\tpct_target_bases_${depth}X\t[format %.4f [expr {(100.0*$totontarget)/$tottarget}]]"
						}
						lappend result "$bamroot\thistodepth\tofftarget_bases_${depth}X\t$totofftarget"
					}
				}
				set out [join {sample source parameter value} \t]\n
				if {$tottarget} {
					append out "$bamroot\thistodepth\ttargetbases\t$tottarget\n"
				}
				append out [join [bsort $result] \n]
				append out \n
				set target2temp [filetemp $target2]
				file_write $target2temp $out
				file rename -force -- $target2temp $target2
			}
		}
		if {[inlist $reports histo] && $ampliconsfile ne ""} {
			set dep1 $bamfile
			set dep2 $ampliconsfile
			set target $sampledir/reports/$bamroot.histo
			set indexext [indexext $bamfile]
			job [job_relfile2name reports_histo- $bamfile] -optional 1 -deps {
				$dep1 $dep2 $dep1.$indexext
			} -targets {$target} -vars {bamroot bamfile} -code {
				analysisinfo_write $dep $target histo_tool genomecomb histo_version [version genomecomb]
				set tempfile [filetemp $target]
				set tempregionfile [filetemp $target]
				cg regcollapse $dep2 > $tempregionfile
				cg bam_histo $tempregionfile $dep {1 5 10 20 50 100 200 500 1000} > $tempfile
				file delete $tempregionfile
				file rename -force -- $tempfile $target
			}
		}
	}
	if {[inlist $reports somalier]} {
		set target $sampledir/reports/somalier-$sample.somalier
		set target2 $sampledir/reports/somalier-AB-plot-$sample.html
		set bamfile [lindex $bamfiles 0]
		set bamindex $bamfile.[indexext $bamfile]
		set sitesfile [gzfile $dbdir/extra/sites*.vcf]
		if {![file exists $sitesfile]} {
			puts stderr "skipping somalier report as there is no sites file found ($dbdir/extra/sites*.vcf)"
		} elseif {![jobfileexists $bamfile]} {
			puts stderr "skipping somalier report as there is no cram/bamfile (in $sampledir)"
		} else {
			set refseq [refseq $dbdir]
			job somalier-$sample -deps {
				$bamfile $bamindex $sitesfile $refseq
			} -targets {
				$target $target2
			} -vars {
				sampledir bamfile sitesfile refseq sample
			} -code {
				mkdir $sampledir/reports/somalier-temp
				set ::env(SOMALIER_SAMPLE_NAME) $sample
				catch_exec somalier extract \
					-d $sampledir/reports/somalier-temp \
					--sites $sitesfile \
					 -f $refseq \
					$bamfile
				file rename -force [glob $sampledir/reports/somalier-temp/*.somalier] $target
				catch_exec somalier AB_plot \
					--sites $sitesfile \
					-o $target2 \
					$target
				rm $sampledir/reports/somalier-temp
			}
		}
	}
	if {[inlist $reports predictgender] && [jobfileexists $resultbamfile]} {
		set target $sampledir/reports/report_predictgender-$sample.tsv
		set varfile [lindex [jobglob -checkcompressed 1 $sampledir/var-*[file_rootname $resultbamfile].tsv] 0]
		set indexfile $resultbamfile.[indexext $resultbamfile]
		if {![file exists [gzfile $dbdir/extra/reg_*_pseudoautosomal.tsv]]} {
			puts stderr "warning: cannot predict gender: no pseudoautosomal regions found ($dbdir/extra/reg_*_pseudoautosomal.tsv*)"
		} else {
			job predictgender-[file_rootname $resultbamfile] -optional 1 -deps {$resultbamfile $indexfile ($varfile)} -vars {resultbamfile dbdir sampledir} -targets {$target} -code {
				analysisinfo_write $dep $target predictgender_tool genomecomb predictgender_version [version genomecomb]
				cg predictgender -dbdir $dbdir $resultbamfile $target
			}
		}
	}
	set fastqfiles [bsort [jobglob \
		$sampledir/ubam/*.bam $sampledir/ubam/*.cram $sampledir/ubam/*.sam \
	]]
	if {![llength $fastqfiles]} {
		set fastqfiles [bsort [jobglob \
			$sampledir/fastq/*.fastq.gz $sampledir/fastq/*.fastq $sampledir/fastq/*.fq.gz $sampledir/fastq/*.fq \
		]]
	}
	if {$paired} {
		set fastqfiles_fw [list_unmerge $fastqfiles 1 fastqfiles_rev]
	} else {
		set fastqfiles_fw $fastqfiles
		set fastqfiles_rev {}
	}
	if {[inlist $reports fastqc] && [llength $fastqfiles]} {
		foreach deps [list $fastqfiles_fw $fastqfiles_rev] dir {fw rev} {
			if {![llength $deps]} continue
			set target $sampledir/reports/fastqc_$dir-$sample.fastqc
			job reports_fastqc-$dir-$sample -time 2:00:00 -deps $deps -targets {
				$target $sampledir/reports/fastqc_$dir-$sample.fastqc/fastqc_data.txt
			} -code {
				analysisinfo_write $dep $target fastqc_prog falco falco_version [version falco]
				file mkdir $target.temp
				set foundreads 0
				foreach fastq $deps {
					if {[fastq_size $fastq 1]} {set foundreads 1 ; break}
				}
				if {!$foundreads} {
					file rename -force -- $target.temp $target
					file_write $target2 ""
				} else {
					if {[llength $deps] == 1} {
						set src [lindex $deps 0]
						if {[file ext $src] in ".cram .bam"} {
							set tempfile [tempfile].fastq.gz
							cg bam2fastq $src $tempfile
							set format fastq.gz
							set src $tempfile
						} else {
							set format fastq[gzext $src]
						}
					} else {
						if {[file ext [lindex $deps 0]] in ".cram .bam"} {
							set newdeps {}
							foreach bam $deps {
								set tempfile [tempfile].fastq.gz
								cg bam2fastq $src $tempfile
								lappend newdeps $tempfile
							}
							set deps $newdeps
						}
						set gzcat [gzcat [lindex $deps 0]]
						set src [tempdir]/stdin
						exec -ignorestderr {*}$gzcat {*}$deps > $src
						set format fastq
					}
					exec -ignorestderr falco -f $format -o $target.temp $src
					if {[file exists $target]} {file delete -force $target}
					file rename -force -- $target.temp $target
				}
			}
		}
	}
	if {[inlist $reports fastqstats] && [llength $fastqfiles]} {
		foreach deps [list $fastqfiles_fw $fastqfiles_rev] dir {fw rev} {
			if {![llength $deps]} continue
			set target $sampledir/reports/report_fastq_$dir-$sample.tsv
			set target2 $sampledir/reports/fastq_stats_$dir-$sample.txt
			set target3 $sampledir/reports/fastx_$dir-$sample.tsv
			job reports_fastq-stats-$dir-$sample -time 5:00:00 -deps $deps -targets {$target $target2 $target3} -vars {sample dir} -code {
				analysisinfo_write $dep $target2 fastq_stats_version [version fastq-stats]
				analysisinfo_write $dep $target3 fastq_stats_version [version fastq-stats]
				set foundreads 0
				foreach fastq $deps {
					if {[fastq_size $fastq 1]} {set foundreads 1 ; break}
				}
				if {!$foundreads} {
					file_write $target1 ""
					file_write $target2 ""
					file_write $target3 ""
				} else {
					if {[llength $deps] >= 1000 || [file extension [gzroot [lindex $deps 0]]] in ".bam .cram .sam"} {
						set o [open [list | fastq-stats -x $target3.temp > $target2.temp] w]
						foreach file $deps {
							if {[file extension [gzroot $file]] in ".bam .cram .sam"} {
								if {[catch {
									catch_exec samtools fastq -T "RG,CB,QT,MI,MM,ML,Mm,Ml" $file >@ $o
								} msg]} {
									regsub -all {\[M::[^\n]+} $msg {} temp
									set temp [list_remove [split $temp \n] {}]
									if {[llength $temp]} {
										error $msg
									}
								}
							} else {
								exec {*}[gzcat $file] $file >@ $o
							}
						}
						close $o
					} else {
						set gzcat [gzcat [lindex $deps 0]]
						exec -ignorestderr {*}$gzcat {*}$deps | fastq-stats -x $target3.temp > $target2.temp
					}
					file_rename $target2.temp $target2
					file_rename $target3.temp $target3
					analysisinfo_write $dep $target fastq_stats_version [version fastq-stats]
					set o [open $target.temp w]
					puts $o [join {sample source parameter value} \t]
					set f [open $target2]
					set dups {}
					while {[gets $f line] != -1} {
						set line [split $line \t]
						foreach {parameter value} $line break
						set parameter [string_change [string trim $parameter] {% pct_}]
						regsub -all {[^a-zA-z]} $parameter _ parameter
						switch $parameter {
							reads {
								puts $o [join [list $sample fastq-stats ${dir}_numreads $value] \t]
							}
							dup_seq {
								lappend dups [lindex $line 2] [lindex $line 3]
							}
							default {
								puts $o [join [list $sample fastq-stats ${dir}_$parameter $value] \t]
							}
						}
					}
					close $f
					puts $o [join [list $sample fastq-stats ${dir}_dups $dups] \t]
					close $o
					file rename -force -- $target.temp $target
				}
			}
		}
	}
	if {[inlist $reports singlecell]} {
		set deps [list]
		lappend deps ([jobgzfile $sampledir/reports/report_fastq_fw-*$sample.tsv])
		lappend deps ([jobgzfile $sampledir/mergedbarcodes.tsv.zst])
		lappend deps [jobgzfile $sampledir/sc_gene_counts_raw-*$sample.tsv]
		lappend deps [jobgzfile $sampledir/sc_gene_counts_filtered-*$sample.tsv sc_gene_counts_filtered-*.tsv]
		lappend deps [jobgzfile $sampledir/sc_isoform_counts_filtered-*$sample.tsv]
		lappend deps [jobgzfile $sampledir/sc_cellinfo_filtered-*$sample.tsv sc_cellinfo_filtered-*.tsv]
		lappend deps [jobgzfile $sampledir/read_assignments-isoquant_sc-*$sample.tsv $sampledir/read_assignments-isoquant_sc*-$sample.tsv]
		lappend deps ([jobgzfile $sampledir/umis_per_cell_raw-*$sample.tsv $sampledir/umis_per_cell_raw*.tsv])
		# set deps "([join $deps ") ("])"
		job reports_singlecell-$sample -optional 1 -deps $deps -targets {
			$sampledir/reports/report_singlecell-$sample.tsv
			$sampledir/reports/report_singlecell-cellgrouping-$sample.tsv
			$sampledir/reports/singlecell-pseudobulk_isoforms-$sample.tsv
			$sampledir/reports/singlecell-isoform_pctcovered-$sample.tsv
		} -vars {
			sampledir
		} -code {
			reports_singlecell $sampledir
		}
	}
	if {[inlist $reports vars]} {
		set refcodingfile [gzfile $dbdir/extra/reg_*_refcoding.tsv]
		foreach varfile [jobglob -checkcompressed 1 $sampledir/var-*.tsv] {
			set sample [file root [file tail [gzroot $varfile]]]
			regsub ^var- $sample {} sample
			set target $sampledir/reports/report_vars-$sample.tsv
			set deps [list $varfile]
			lappend deps "($refcodingfile)"
			if {$targetfile ne ""} {lappend deps $targetfile}
			job reports_vars-$sample -deps $deps -targets {
				$target
			} -vars {
				sample varfile targetfile refcodingfile dbdir build
			} -code {
				analysisinfo_write $dep $target report_vars_tool genomecomb report_vars_version [version genomecomb]
				cg_report_vars -sample $sample -targetfile $targetfile -refcodingfile $refcodingfile $dep $target
			}
		}
	}
	if {[inlist $reports covered]} {
		foreach dep [jobglob -checkcompressed 1 $sampledir/sreg-*.tsv] {
			set sample [file root [file tail [gzroot $dep]]]
			regsub ^sreg- $sample {} sample
			set target $sampledir/reports/report_covered-$sample.tsv
			job reports_covered-$sample -deps {$dep} -targets {$target} -vars sample -code {
				analysisinfo_write $dep $target report_covered_tool genomecomb report_covered_version [version genomecomb]
				set f [open $target.temp w]
				puts $f [join {sample source parameter value} \t]
				if {[llength [cg select -h $dep]] != 0} {
					set temp [split [exec cg covered $dep] \n]
					foreach line [lrange $temp 1 end] {
						foreach {chr cov} $line break
						puts $f $sample\tgenomecomb\tcovered_$chr\t$cov
					}
				}
				close $f
				file rename -force -- $target.temp $target
			}
		}
	}
}

proc cg_process_reports {args} {
	set args [job_init {*}$args]
	if {[llength $args] < 1} {
		errorformat process_reports
	}
	process_reports_job {*}$args
	job_wait
}
