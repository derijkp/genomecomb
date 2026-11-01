proc cg_install {args} {
	set bindir {}
	set refdir {}
	cg_options annotate args {
		-refdir {set refdir $value}
		-bindir {set bindir $value}
	} {} 0 ...
	unset -nocomplain typea
	unset -nocomplain urla
	unset -nocomplain knowna
	foreach {item type url} {
		hg38	ref	https://genomecomb.bioinf.be/download/refdb_hg38-0.109.0.tar.gz
		hg38-cadd	ref	https://genomecomb.bioinf.be/download/refdb_hg38-cadd-0.109.0.tar.gz
		hg38-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_hg38-minimap2-0.109.0.tar.gz
		hg38-star	ref	https://genomecomb.bioinf.be/download/refdb_hg38-star-0.109.0.tar.gz
		hg38-dbnsfp	ref	https://dbnsfp.s3.amazonaws.com/dbNSFP4.5a.zip
		liftover	ref	https://genomecomb.bioinf.be/download/refdb_liftover-0.106.0.tar.gz
		mm39	ref	https://genomecomb.bioinf.be/download/refdb_mm39-0.110.0.tar.gz
		mm39-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_mm39-minimap2-0.110.0.tar.gz
		mm39-star	ref	https://genomecomb.bioinf.be/download/refdb_mm39-star-0.110.0.tar.gz
		mm10	ref	https://genomecomb.bioinf.be/download/refdb_mm10-0.110.0.tar.gz
		mm10-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_mm10-minimap2-0.110.0.tar.gz
		mm10-star	ref	https://genomecomb.bioinf.be/download/refdb_mm10-star-0.110.0.tar.gz
		tair10	ref	https://genomecomb.bioinf.be/download/refdb_tair10-0.110.0.tar.gz
		tair10-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_tair10-minimap2-0.110.0.tar.gz
		tair10-star	ref	https://genomecomb.bioinf.be/download/refdb_tair10-star-0.110.0.tar.gz
		sacCer3	ref	https://genomecomb.bioinf.be/download/refdb_sacCer3-0.106.0.tar.gz
		sacCer3-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_sacCer3-minimap2-0.106.0.tar.gz
		sacCer3-star	ref	https://genomecomb.bioinf.be/download/refdb_sacCer3-star-0.106.0.tar.gz
		ce11	ref	https://genomecomb.bioinf.be/download/refdb_ce11-0.106.0.tar.gz
		ce11-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_ce11-minimap2-0.106.0.tar.gz
		dm6	ref	https://genomecomb.bioinf.be/download/refdb_dm6-0.106.0.tar.gz
		dm6-minimap2	ref	https://genomecomb.bioinf.be/download/refdb_dm6-minimap2-0.106.0.tar.gz

		clair3	bin	https://genomecomb.bioinf.be/download/extra/clair3-2.0.1-linux-x86_64.tar.gz
		cutesv	bin	https://genomecomb.bioinf.be/download/extra/cutesv-2.1.3-linux-x86_64.tar.gz
		dirR	bin	https://genomecomb.bioinf.be/download/extra/dirR-4.2.1-2-linux-x86_64.tar.gz
		flair	bin	https://genomecomb.bioinf.be/download/extra/flair-2.0-linux-x86_64.tar.gz
		flames	bin	https://genomecomb.bioinf.be/download/extra/flames-c1_413e09c-linux-x86_64.tar.gz
		flye	bin	https://genomecomb.bioinf.be/download/extra/flye-2.9.2-linux-x86_64.tar.gz
		gatk3	bin	https://genomecomb.bioinf.be/download/extra/GATK-3.8.1.0-gf15c1c3ef-java.tar.gz
		gatk	bin	https://genomecomb.bioinf.be/download/extra/gatk-4.6.2.0-linux-x86_64.tar.gz
		hisat2	bin	https://genomecomb.bioinf.be/download/extra/hisat2-2.2.1-linux-x86_64.tar.gz
		bowtie2	bin	https://genomecomb.bioinf.be/download/extra/bowtie2-2.5.5-linux-x86_64.tar.gz
		isoquant	bin	https://genomecomb.bioinf.be/download/extra/isoquant-3.12.2-linux-x86_64.tar.gz
		java-1.8	bin	https://genomecomb.bioinf.be/download/extra/java-1.8.0-openjdk-1.8.0.275.b01-0-linux-x86_64.tar.gz
		longshot	bin	https://genomecomb.bioinf.be/download/extra/longshot-1.0.0-linux-x86_64.tar.gz
		lumpy	bin	https://genomecomb.bioinf.be/download/extra/lumpy-0.3.1-linux-x86_64.tar.gz
		manta	bin	https://genomecomb.bioinf.be/download/extra/manta-1.6.0-linux-x86_64.tar.gz
		medaka	bin	https://genomecomb.bioinf.be/download/extra/medaka-1.4.4-linux-x86_64.tar.gz
		minimap2	bin	https://genomecomb.bioinf.be/download/extra/minimap2-2.31-linux-x86_64.tar.gz
		nanopolish	bin	https://genomecomb.bioinf.be/download/extra/nanopolish-0.13.2-linux-x86_64.tar.gz
		nextflow	bin	https://genomecomb.bioinf.be/download/extra/nextflow-22.10.0-linux-x86_64.tar.gz
		java	bin	https://genomecomb.bioinf.be/download/extra/openjdk-22-linux-x86_64.tar.gz
		picard	bin	https://genomecomb.bioinf.be/download/extra/picard-3.4.0-linux-x86_64.tar.gz
		python3	bin	https://genomecomb.bioinf.be/download/extra/python3-3.9-linux-x86_64.tar.gz
		sniffles	bin	https://genomecomb.bioinf.be/download/extra/sniffles-2.8.0-linux-x86_64.tar.gz
		sqanti3	bin	https://genomecomb.bioinf.be/download/extra/sqanti3-4.2-linux-x86_64.tar.gz
		star	bin	https://genomecomb.bioinf.be/download/extra/STAR-2.7.9a_2021-06-25-linux-x86_64.tar.gz
		strelka	bin	https://genomecomb.bioinf.be/download/extra/strelka-2.9.10-linux-x86_64.tar.gz
		qorts	bin	https://genomecomb.bioinf.be/download/extra/QoRTs-1.3.6.tar.gz
		rnaseqc	bin	https://github.com/getzlab/rnaseqc/releases/download/v2.4.2/rnaseqc.v2.4.2.linux.gz
		modkit	bin	https://genomecomb.bioinf.be/download/extra/modkit-0.6.4-linux-x86_64.tar.gz
		AnnotSV	bin	https://genomecomb.bioinf.be/download/extra/AnnotSV-3.5.10-linux-x86_64.tar.gz
		somalier	bin	https://github.com/brentp/somalier/releases/download/v0.3.3/somalier

		ont	preset	{minimap2 sniffles cutesv clair3 modkit somalier}
		ontr	preset	{minimap2 isoquant clair3 somalier}
		srs	preset	{gatk gatk3 picard java-1.8 strelka manta lumpy java somalier}
		rseq	preset	{star qorts gatk gatk3 java somalier}
		scywalker	preset	{minimap2 isoquant dirR somalier}
	} {
		set typea($item) $type
		set urla($item) $url
		lappend knowna($type) $item
	}
	set errorlist "presets: $knowna(preset)\nbinaries: $knowna(bin)\nreferences: $knowna(ref)"
	if {![llength $args]} {
		error "no item given, must be one or more of:\n$errorlist"
	}

	if {$bindir eq ""} {
		set bindir $::genomecombdir/extra
	}
	if {$refdir eq ""} {
		set refdir [file dir $::genomecombdir]/refseq
	}
	set items {}
	foreach item $args {
		if {![info exists typea($item)]} {
			error "cannot install: unknown item $item"
		}
		set type $typea($item)
		if {$type eq "preset"} {
			foreach item $urla($item) {
				if {![info exists urla($item)]} {
					error "unknown item $item, must be one of:\n$errorlist"
				}
				lappend items $item
			}
		} else {
			if {![info exists urla($item)]} {
				error "unknown item $item, must be one of:\n$errorlist"
			}
			lappend items $item
		}
	}
	set items [list_remdup $items]
	foreach item $items {
		set type $typea($item)
		set url $urla($item)
		if {$type eq "bin"} {
			puts "Downloading $item ($type) from $url"
			mkdir $bindir
			cd $bindir
			set tempfile [tempdir]/[file tail $url]
			wgetfile $urla($item) $tempfile
			puts "Unpacking $item ($type) in $bindir from $url"
			if {[regexp {\.tar\.gz$} $url]} {
				exec tar xvzf $tempfile
				file delete $tempfile
			} else {
				if {[regexp {.gz$} $url]} {
					exec gunzip $tempfile
					set tempfile [gzroot $tempfile]
				}
				chmod ug+x $tempfile
				if {[regexp {[0-9.-]+$} [lindex [file split $url] end-1] v]} {
					file rename -force $tempfile $bindir/$item-$v
					mklink $bindir/$item-$v $bindir/$item
				} else {
					file rename $tempfile $bindir/$item
				}
			}
		} else {
			puts "Downloading $item ($type) from $url"
			mkdir $refdir
			cd $refdir
			if {$item eq "hg38-dbnsfp"} {
				set dbnsfpurl https://dbnsfp.s3.amazonaws.com/dbNSFP4.5a.zip
				set dbnsfpbuild hg38
				puts "$item: This may take a lot longer than others, as this is not preconverted:"
				puts "It is downloaded directly from the soure ($dbnsfpurl) and converted on your machine"
				puts "It's use is limited by a license, read this before use"
				puts "Installing $item ($type) in $refdir ..."
				mkdir hg38 ; cd hg38
				cg download_dbnsfp extra/var_hg38_dbnsfp.tsv.zst hg38 $dbnsfpurl $dbnsfpbuild
			} else {
				set tempfile [tempdir]/[file tail $url]
				wgetfile $urla($item) $tempfile
				puts "Installing $item ($type) in $refdir from $url"
				exec tar xvzf $tempfile
				file delete $tempfile
			}
		}
	}
}
