#!/usr/bin/perl


############################################################################################
# Copyright (C) Nicolas Thierry-Mieg, 2019-2025
#
# This file is part of grexome-TIMC-Primary and grexome-TIMC-Secondary, written by
# Nicolas Thierry-Mieg (CNRS, France) Nicolas.Thierry-Mieg@univ-grenoble-alpes.fr
#
# This program is free software: you can redistribute it and/or modify it under 
# the terms of the GNU General Public License as published by the Free Software 
# Foundation, either version 3 of the License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
# without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with this program.
# If not, see <https://www.gnu.org/licenses/>.
############################################################################################


# NTM
# 09/07/2019 (as _strelka version, but starting from the older GATK version)


# Parses on stdin a Strelka/GATK/elPrep/deepVariant GVCF file with one or more
# sample data columns;
# Args: see $USAGE.
# Prints to stdout a VCF (default) or GVCF (with --keepHR) file where:
# - samples that don't appear in $samplesFile "sampleID" column are removed
#   (allows to discard data for samples that are in the GVCF but were
#   obsoleted as dupes);
# - ignore all samples except the $samplesOfInterest, if specified;
# - QUAL is cleared to '.';
# - INFO is cleared to '.' (except for non-variant blocks with --keepHR, where 
#      INFO is kept as-is since END= is required)
# - phased genotypes x|y are replaced by unphased x/y;
# - hemizygous calls x (strelka) or x/* or */x (gatk) are replaced by HV x/x;
# - the new and useless GATK "weAreInAHomoDel" calls */* are replaced by ./.;
# - the variant calls in data columns are replaced by ./. if a QC call-condition
#   is not met (see "heuristics"), or if previous call was '.' (the Strelka NOCALL);
# - without --keepHR, lines where every sample is now ./. or 0/0 are skipped;
# - with --keepHR, lines where every sample is now ./. are skipped;
# - the bogus read counts for the new '*' ALT used by GATK4 are substracted from DP and AD;
# - AF is moved (if it pre-exists) or added (otherwise) to FORMAT right after GT, 
#   and every 0/x or x/x call gets for AF the fraction of reads supporting the x ALT
#   (rounded to 2 decimals), HR and x/y calls get '.';
# - DP is moved (if it pre-exists) or added (otherwise, eg deepVariant non-variant blocks
#   and some strelka indels) to FORMAT right after AF, and set to sumOfADs if DP didn't exist
#   or was smaller than sumOfADs (ignoring the new GATK4 AD for the '*' ALT, as indicated above);
# - fix blatantly wrong genotype calls, see "heuristics" below;
# - ALTs that are not called in any sample (after fixing errors) are removed, and
#   DATA values are adjusted accordingly: GT is fixed (new ALT indexes), AD/ADF/ADR/VAF and
#   PL values for removed ALTs are discarded (but the corresponding reads are still
#   counted in DP, see sumOfADs above);
# - REF + remaining ALTs are normalized (but not left-aligned): 
#   * remove bases present at the end of REF and all ALTs;
#   * remove bases present at the start of REF and all ALTs, and increase POS accordingly
# - work around strelka "feature": indel positions can be preceded by an HR call
#   that includes the first base of the indel (HR call at $pos or non-variant block
#   with END=$pos followed by indel call at the same $pos), this bogus HR call is removed.
#
###########
# NOTES on normalization of variants:
# - this script does NOT left-align variants
# - it also doesn't try to merge lines with overlapping REFs or identical POS values,
#   even if this results from our renormalization (where POS can increase): if this
#   occurs it means the clash was already present, even if it wasn't explicit.
# Downstream tools need to be aware of this. 4_mergeGVCFs.pl is, and tries to do
# the right thing.

use strict;
use warnings;
use File::Basename qw(basename);
use FindBin qw($RealBin);
use Getopt::Long;
use POSIX qw(strftime);
use Parallel::ForkManager;

use lib "$RealBin";
use grexome_metaParse qw(parseSamples);


# we use $0 in every stderr message but we really only want
# the program name, not the path
$0 = basename($0);


#############################################
## hard-coded stuff that shouldn't change much

# max number of lines to read in a single batch. Each batch is then
# processed by a worker thread.
# Will be rescaled depending on the number of samples in the GVCF.
# Reduce if you are running out  of RAM or filling up $tmpDir (which
# should be on a RAMDISK),
# increase if jobs are almost instantaneous (because you are then 
# wasting time in parallelization overhead)
my $batchSize = 500000;


# heuristics for fixing low-quality or blatantly wrong genotype calls 
# [$dp below represents the fixed DP ie max(DP,sumOfADs), except for non-variant
#      blocks where it is MIN_DP]:
# if $dp < $minDP , any call becomes NOCALL
# if $dp * AF < $minAD and call was REF/VAR or VAR/VAR, call becomes NOCALL
# if max(GQ,GQX) < $minGQ , any call becomes NOCALL
# if AF < $minAF and call was REF/VAR or VAR/VAR, call becomes NOCALL
# if strand-specific counts are available and on one of the strands, depth >= $minDP
#     and af < $minAF_STRAND, call becomes NOCALL
# if $dp >= $minDP_HV and AF >= $minAF_HV , call becomes HV
# if $dp >= $minDP_HET and AF >= $minAF_HET and AF <= $maxAF_HET, call becomes HET
my %filterParams = (
    "minDP" => 10,
    "minAD" => 4,
    "minGQ" => 20,
    "minAF" => 0.15,
    "minAF_STRAND" => 0.08,
    "minDP_HV" => 20,
    "minAF_HV" => 0.90,
    "minDP_HET" => 20,
    "minAF_HET" => 0.25,
    "maxAF_HET" => 0.75);


#############################################
## options / params from the command-line

# samples metadata XLSX, no default
my $samplesFile;

# comma-separated list of samples of interest, if not empty all
# other samples are skipped. If empty every sample is kept.
my $samplesOfInterest;

# keepHR: if true keep lines even if they have only homoref calls 
# (ie produce GVCF), otherwise HR-only lines are skipped (produce VCF)
my $keepHR = '';

# for multi-threading, need to create a tmpDir. It will be removed
# when we are done and must not pre-exist (but it's parent must exist).
# To improve performance it should be on a ramdisk.
my $tmpDir = "tmpdir_filterBadCalls/";

# number of parallel jobs to run
my $numJobs = 16;

# if $verbose > 0 print more info to stderr (currently about 
# fixed genotype calls), larger values increase verbosity
my $verbose = 0;

# help: if true just print $USAGE and exit
my $help = '';

my $USAGE = "Parse a Strelka/GATK4/elPrep5/deepVariant GVCF on stdin, print to stdout a similar GVCF or VCF where:
- calls that fail basic QC tests are changed to NOCALL,
- calls that are blatantly wrong are fixed,
- ALTs that are never called are removed,
- lines are only printed if at least one sample still has some genotype call (including HomoRefs with --keepHR).

Arguments [defaults] (all can be abbreviated to shortest unambiguous prefixes):
--samplesFile [no default] : samples metadata xlsx file, with path
--samplesOfInterest [default = all samples in xlsx] : comma-separated list of sampleIDs of interest (other samples are ignored)
--keepHR : keep lines even if the only genotype call is homoref
--tmpdir [default = $tmpDir] : subdir where tmp files will be created (on a RAMDISK if possible), it must 
         not pre-exist (but it's parent must exist) and it will be removed after execution
--jobs N [default = $numJobs] : number of parallel jobs=threads to run
--verbose N [default $verbose] : if > 0 increase verbosity on stderr
--help : print this USAGE";

# construct string with full command-line for adding to headers, must be
# done before GetOptions
my $addToHeader = "$0 ".join(" ",@ARGV);
chomp($addToHeader);
$addToHeader .= " > ".`readlink -f /proc/$$/fd/1` ;
chomp($addToHeader);
$addToHeader .= " 2> ".`readlink -f /proc/$$/fd/2` ;
chomp($addToHeader);
$addToHeader = "##filterBadCalls=<commandLine=\"$addToHeader\">\n";

GetOptions ("samplesFile=s" => \$samplesFile,
            "samplesOfInterest=s" => \$samplesOfInterest,
            "keepHR" => \$keepHR,
            "jobs=i" => \$numJobs,
            "verbose=i" => \$verbose,
            "tmpdir=s" => \$tmpDir,
            "help" => \$help)
    or die("E $0: Error in command line arguments\n$USAGE\n");

# make sure required options were provided and sanity check them
($help) && die "$USAGE\n\n";

($samplesFile) || die "E $0: you must provide a samplesFile file\n\n$USAGE\n";
(-f $samplesFile) || die "E $0: the supplied samplesFile file doesn't exist\n";

(-e $tmpDir) && 
    die "E $0: tmpDir $tmpDir exists, please remove or rename it, or provide a different one with --tmpdir\n";
# we will mkdir after checking other args

if ($numJobs < 2) {
    # need at least one job for eatTmpFiles and one worker, more is better
    warn "W $0: this program requires at least two worker threads, setting jobs=2\n";
    $numJobs = 2;
}

my $now = strftime("%F %T", localtime);
warn "I $now: $0 - starting to run\n";


#########################################################
# parse samples metadata file to grab sampleIDs, limit to samples of interest

# key==existing sample of interest, value==1
my %samples = ();

# just use the first hashref from parseSamples, ignoring pathologyIDs
my ($s2pathoR) = &parseSamples($samplesFile);
foreach my $s (keys %$s2pathoR) {
    $samples{$s} = 1;
}

if ($samplesOfInterest) {
    # make sure every listed sample is in %samples and promote it's value to 2
    foreach my $soi (split(/,/, $samplesOfInterest)) {
        ($samples{$soi}) ||
            die "E $0: processing samplesOfInterest: a specified sample $soi does not exist in the samples metadata file\n";
        ($samples{$soi} == 1) ||
            warn "W $0: processing samplesOfInterest: sample $soi was specified twice, is that a typo?\n";
        $samples{$soi} = 2;
    }
    # now demote the SOIs to 1 and ignore all other samples
    foreach my $s (keys %samples) {
        if ($samples{$s} == 2) {
            $samples{$s} = 1;
        }
        else {
            delete($samples{$s});
        }
    }
}

#############################################
# deal with headers

# array, same number of elements as there are columns in the #CHROM line
# (and hence in each data line), value is true iff column must be skipped
# (corresponding to samples that no longer exist or are obsoleted in samplesFile, 
# eg they were dupes of other samples with better sequencing)
my @skippedCols = ();

# accumulator for header, so we can avoid printing anything if stdin doesn't 
# contain any samples (of interest)
my $headerToPrint = "";

# parse header, just copy it except #CHROM
while(my $line = <STDIN>) {
    if ($line =~ /^##/) {
        $headerToPrint .= $line;
    }
    elsif ($line =~ /^#CHROM/) {
        # add ##comment with full command line run
        $headerToPrint .= $addToHeader;
        # remove samples that don't exist in $samplesFile (anymore) or are not of interest
        # also remember if at least one sample remains
        my $goodSamples = 0;
        chomp($line);
        my @fields = split(/\t/,$line);
        # rescale $batchSize to avoid high RAM usage of workers if input has many columns
        $batchSize /= 1 + int(@fields / 20);
        foreach my $i (reverse(9..$#fields)) {
            # reverse so we can splice bad columns out
            if (! $samples{$fields[$i]}) {
                splice(@fields,$i,1);
                $skippedCols[$i] = 1;
            }
            else {
                $goodSamples = 1;
            }
        }
        if (! $goodSamples) {
            # STDIN doesn't contain any samples of interest
            die "W $0: no valid samples (of interest) here, nothing to do\n";
        }
        else {
            $headerToPrint .= join("\t",@fields)."\n";
            print $headerToPrint;
            last;
        }
    }
    else {
        die "E $0: parsing header, found bad line:\n$line";
    }
}

# looks AOK, can mkdir
mkdir($tmpDir) || 
    die "E $0: cannot mkdir tmpDir $tmpDir\n";

# flush stdout before starting our eatTmpFiles job
STDOUT->flush();


#############################################
# read data lines

# create fork manager
my $pm = new Parallel::ForkManager($numJobs);

# $childFailed will become non-zero if at least one child died
my $childFailed = 0;
# Set up a callback so the parent knows if a child dies
$pm->run_on_finish( sub { ($_[1]) && ($childFailed=1) });

# spawn a child process that waits for workers to finish producing batches,
# and prints the tmpfiles to stdout in correct order, cleaning up behind itself
if (! $pm->start) {
    &eatTmpFiles($tmpDir);
    $pm->finish;
}

# number of the current batch
my $batchNum = 0;

# for making sure a batch doesn't start with an indel, stores the chomped
# first line to place in the next batch (or '' if there are no more lines)
my $lineForNextBatch = <STDIN>;
chomp($lineForNextBatch);

# max possible POS (in current batch) of an indel after renormalization,
# this is needed to make sure we don't end a batch with an indel that,
# after renormalization, goes beyond the beginning of the next batch
my $maxPossibleIndelPos = 0;
# chrom of the latest indel of this batch, if we changed chrom and we
# have enough lines we can end the batch for sure
my $prevChr = "";

while ($lineForNextBatch) {
    if ($childFailed) {
        $now = strftime("%F %T", localtime);
        die "E $now: $0 FAILED - some child died, no point going on\n";
    }
    $batchNum++;
    my @lines = ($lineForNextBatch);
    $lineForNextBatch = '';
    my $eaten = 0;
    while (my $line = <STDIN>) {
        chomp($line);
        if ($line =~ /^([^\t]+)\t([^\t]+)\t[^\t]+\t(.[^\t]+)\t(.[^\t]+)\t/) {
            # at least 2 chars in REF and in ALT, could be an indel whose POS may change
            my ($chr,$pos,$ref,@alts) = ($1,$2,$3,split(/,/,$4));
            # after normalizing, the new pos could be at most POS + min(lengthOfRef,lengthOfLongestAlt) - 1
            my $maxAlt = 1;
            foreach my $alt (@alts) {
                (($alt eq '<NON_REF>') || ($alt eq '<*>')) && next;
                (length($alt) > $maxAlt) && ($maxAlt = length($alt));
            }
            my $maxPos = length($ref);
            ($maxPos > $maxAlt) && ($maxPos = $maxAlt);
            $maxPos += $pos - 1;
            # OK, remember maxPos and chr unless a previous indel went further
            if ($maxPossibleIndelPos < $maxPos) {
                $maxPossibleIndelPos = $maxPos;
                $prevChr = $chr;
            }
        }

        if ($eaten >= $batchSize) {
            # batch has enough lines
            if ($line =~ /^([^\t]+)\t([^\t]+)\t[^\t]+\t.\t([^\t]+)\t/) {
                # $line has a single-char REF...
                my ($chr,$pos,$alts) = ($1,$2,$3);
                if (($chr ne $prevChr) ||
                    (($pos > $maxPossibleIndelPos) && 
                     (($alts eq '<NON_REF>') || ($alts =~ /^.,<NON_REF>$/) || ($alts =~ /^.$/) ||
                      ($alts eq '<*>') || ($alts =~ /^.,<*>$/) || ($alts =~ /^.$/)))) {
                    # we changed chrom, OR
                    # we are far enough from closest indel AND non-variant or single-char ALT => can't be an indel
                    # [NOTE: deepVariant uses <*> the same way GATK uses <NON_REF>, a bit confusing because GATK
                    #  also uses * as an ALT allele, but it's fine: for GATK it's * not <*> ]
                    $lineForNextBatch = $line;
                    last;
                }
            }
        }
        # if we didn't "last" batch isn't full yet, or $line is too close to closest indel 
        # or might itself be an indel -> in all cases eat it
        push(@lines,$line);
        $eaten++;
    }

    # let worker threads take it from there
    $pm->start && next;
    # NOTE: IF YOU CHANGE the tmp filenames below ($tmpOut, $tmpOutFlag),
    # you MUST EDIT &eatTmpFiles()

    # create tmp output filehandle for this batch
    my $tmpOut = "$tmpDir/$batchNum.vcf";
    open(my $tmpOutFH, "> $tmpOut") || die "E $0: cannot open $tmpOut for writing\n";

    # process this batch
    &processBatch(\@lines,$tmpOutFH,\%filterParams,\@skippedCols,$keepHR,$verbose);

    # done, close tmp FH and create flag-file
    close($tmpOutFH) || die "E $0: cannot close tmp outFH $tmpOutFH\n";
    my $tmpOutFlag = "$tmpDir/$batchNum.done";
    open(OUTFLAG, "> $tmpOutFlag") || die "E $0: cannot open flagfile $tmpOutFlag for writing\n";
    print OUTFLAG "$batchNum\n";
    close(OUTFLAG);
    $pm->finish;
}

# some children are still processing batches, but we know the last
# batchNum that will ever exist, tell &eatTmpFiles() so it can exit
# (of course if you change $tmpOutLast you have to edit &eatTmpFiles)
my $tmpOutLast = "$tmpDir/lastBatch";
open(OUTLAST, "> $tmpOutLast") || die "E $0: cannot open tmp-last-file $tmpOutLast for writing\n";
print OUTLAST "$batchNum\n";
close OUTLAST;

$pm->wait_all_children;

$now = strftime("%F %T", localtime);
if ($childFailed) {
    die "E $now: $0 FAILED\n";
}
else {
    rmdir($tmpDir) || 
        die "E $now: $0 - all done but cannot rmdir tmpDir $tmpDir, why? $!\n";
    warn "I $now: $0 - ALL DONE, completed successfully!\n";
}


#############################################
## subs


# process a batch of lines
# args:
# - ref to array of chomped lines
# - outFH open filehandle to print to
# - hashref with filter params
# - ref to array saying which columns to skip
# - $keepHR: HR-only lines are skipped if false, kept if true
# - $verbose, 0 is quiet, increase value for more verbosity
#
# WARNING: if a batch ends with a non-variant call or block and the
# next batch starts with an indel, the prevToPrint mechanism to work
# around a strelka bug (indels can be preceded by an HR call at the same POS)
# won't work at the batch boundary. Similarly indel positions may get their
# POS increased when normalizing, and this could result in out-of-order
# positions if a batch ends with an indel that can be renormalized into
# the next batch.
# To avoid this, batches shouldn't start with an indel position and should
# end with enough non-indel positions after the last indel.
sub processBatch {
    (@_ == 6) || die "E $0: processBatch needs 6 args\n";
    my ($linesR,$outFH,$filterParamsR,$skippedColsR,$keepHR,$verbose) = @_;

    # counters for number of blatant errors fixed to HV or HET, and for fixed DPs
    # and strand-discordant calls fixed to NOCALL
    my $fixedToHV = 0;
    my $fixedToHET = 0;
    my $fixedDP = 0;
    my $discordant = 0;
    
    # delay printing lines so we can decrement END= if needed
    # (to work-around strelka bug: indels can be preceded by HR calls
    # at the same POS or by non-variant blocks whose END= goes one too far)
    # => our solution: delete the HR call at the same POS as an indel
    my @prevToPrint = ();
    
    foreach my $line (@$linesR) {
        # $keepLine: boolean, true if at least one non-'*' ALT is called for at 
        # least one sample after cleaning and filtering
        my $keepLine = 0;
        my @data = split(/\t/, $line);
        (@data >= 10) || die "E $0: no sample data in line?\n$line\n";

        # if not --keepHR and there is no ALT in line, skip immediately
        (! $keepHR) && (($data[4] eq '.') || ($data[4] eq '<NON_REF>') || ($data[4] eq '<*>')) && next;
        # GATK4 produces useless lines where there are NO sequencing reads
        # (where FORMAT is eg GT or GT:GQ:PL), skip them immediately:
        # any line with supporting reads must have a DP or MIN_DP or AD field
        ($data[8] =~ /:DP:/) || ($data[8] =~ /:MIN_DP:/) || ($data[8] =~ /:AD:/) ||
            ($data[8] =~ /:DP$/) || ($data[8] =~ /:MIN_DP$/) || ($data[8] =~ /:AD$/) || next;

        # after parsing the line, $altsCalled[$i] will be true iff $alts[$i] is part of
        # a called geno for at least one sample
        my @alts = split(/,/,$data[4]);
        my @altsCalled;
        # grab alleleNum of ALT '*' if it's present
        my $starNum = -1;
        foreach my $alti (0..$#alts) {
            ($alts[$alti] eq '*') && ($starNum = $alti + 1) && last;
        }
        # first 9 fields are copied as-is except: QUAL is cleared, INFO is cleared except 
        # if it contains END=, and AF:DP: are moved or added to FORMAT after GT
        # NOTE: ALT may be modified later (remove uncalled ALTs and normalize remaining ALTs)
        my @lineToPrint = @data[0..4];
        # clear QUAL, copy FILTER
        push(@lineToPrint, '.', $data[6]);
        # copy INFO if it contains END=, clear otherwise
        if ($data[7] =~ /^END=/) {
            push(@lineToPrint, $data[7]);
        }
        else {
            push(@lineToPrint, '.');
        }

        my $format = $data[8];
        # %format: key is a FORMAT key (eg DP), value is the index of that key in $format
        my %format;
        {
            my @format = split(/:/, $format);
            foreach my $i (0..$#format) {
                $format{$format[$i]} = $i ;
            }
        }
        # sanity: make sure the fields we need are there
        (defined $format{"GT"}) || die "E $0: no GT key in FORMAT string for line:\n$line\n";
        (defined $format{"GQ"}) || (defined $format{"GQX"}) ||die "E $0: no GQ or GQX key in FORMAT string for line:\n$line\n";
        (defined $format{"AD"}) || (defined $format{"DP"}) || (defined $format{"MIN_DP"}) ||
            die "E $0: no AD or DP or MIN_DP key in FORMAT string for line:\n$line\n";

        my $newFormat = $format.':';
        # if AF and DP aren't already right after GT we move / create them there
        if ($newFormat !~ /^GT:AF:DP:/) {
            # remove them if they pre-existed
            $newFormat =~ s/:AF:/:/;
            $newFormat =~ s/:DP:/:/;
            # in any case add them after GT
            ($newFormat =~ s/^GT:/GT:AF:DP:/)  || 
                die "E $0: cannot add AF:DP: after GT in format: $format\n";
        }
        # remove trailing ':'
        (chop($newFormat) eq ':') || die "E $0: chopping newformat $newFormat failed, impossible\n";
        
        push(@lineToPrint, $newFormat);

        # now deal with actual data fields
        foreach my $i (9..$#data) {
            ($skippedColsR->[$i]) && next;
            my $thisData = $data[$i];
            # if genotype is already '.' or './.' == NOCALL, just use ./.
            if (($thisData =~ m~^\.$~) || ($thisData =~ m~^\.:~) || ($thisData =~ m~^\./\.~)) {
                push(@lineToPrint, './.') ;
                next;
            }
            # also if call is */* or *|* , just replace with ./.
            if ($thisData =~ m~^$starNum[/|]$starNum:~) {
                push(@lineToPrint, './.') ;
                next;
            }

            # otherwise examine content and apply filters
            my @thisData = split(/:/, $thisData) ;

            # if FT exists and is not '.' or PASS, change to NOCALL
            if ((defined $format{"FT"}) && (defined $thisData[$format{"FT"}]) &&
                ($thisData[$format{"FT"}] ne '.') && ($thisData[$format{"FT"}] ne 'PASS')) {
                push(@lineToPrint, './.') ;
                next;
            }

            # calculate $gq = max(GQ,GQX) making sure things are defined.
            # $gq stays at -1 if GQ and GQX are both undef or '.'
            my $gq = -1;
            if ((defined $format{"GQ"}) && (defined $thisData[$format{"GQ"}]) && ($thisData[$format{"GQ"}] ne '.')) {
                $gq = $thisData[$format{"GQ"}];
            }
            if ((defined $format{"GQX"}) && (defined $thisData[$format{"GQX"}]) &&
                ($thisData[$format{"GQX"}] ne '.') && ($thisData[$format{"GQX"}] > $gq)) {
                $gq = $thisData[$format{"GQX"}];
            }
            if ($gq < $filterParamsR->{"minGQ"}) {
                # GQ and GQX (if it exists) are both undef or too low, change to NOCALL
                push(@lineToPrint, './.') ;
                next;
            }

            # clean up GTs -> normalize to unphased, biallelic, sorted genotype
            $thisData[$format{"GT"}] = &cleanGT($thisData[$format{"GT"}], $starNum);

            # if '*' is in ALTs we want to ignore any (bogus) reads attributed to it in DP and AD
            # NOTE: we don't touch anything else (eg GQ, PL, SB, and GATK can't output ADF/ADR currently)
            if (($starNum != -1) && (defined $format{"AD"}) && (defined $thisData[$format{"AD"}]) &&
                ($thisData[$format{"AD"}]  =~ /^[\d,]+$/)) {
                # '*' is in ALTs and AD is defined and has data
                my @ADs = split(/,/,$thisData[$format{"AD"}]);
                # sanity
                (@ADs == 1 + @alts) ||
                    die "E $0: WTF! AD has wrong number of values in $thisData from line:\n$line\n";
                # sanity: '*' means this is GATK and if we have AD in GATK we must have DP
                ((defined $format{"DP"}) && (defined $thisData[$format{"DP"}]) && ($thisData[$format{"DP"}] =~ /^\d+$/)) ||
                    die "E $0: WTF! we have AD but not DP in $thisData from line:\n$line\n";
                # decrement DP as needed and set AD for '*' to 0
                $thisData[$format{"DP"}] -= $ADs[$starNum];
                $ADs[$starNum] = 0;
                $thisData[$format{"AD"}] = join(',', @ADs);
            }

            # find the "real" read depth at current position: max(DP, sumOfADs), or MIN_DP if in a non-var block
            # Along the way, fix DP to sumOfADs if it's smaller (variant caller bugs)
            # we will also populate DP with sumOfADs right after AF if DP didn't exist,
            # but we must do this later so we don't mess up the %format mappings
            my $thisDP = -1;
            if ((defined $format{"DP"}) && (defined $thisData[$format{"DP"}]) && ($thisData[$format{"DP"}] ne '.')) {
                $thisDP = $thisData[$format{"DP"}];
            }
            if ((defined $format{"AD"}) && (defined $thisData[$format{"AD"}]) && ($thisData[$format{"AD"}] =~ /^[\d,]+$/)) {
                my $sumOfADs = 0;
                foreach my $ad (split(/,/,$thisData[$format{"AD"}])) {
                    $sumOfADs += $ad;
                }
                if ($thisDP < $sumOfADs) {
                    if ($thisDP > -1) {
                        # DP exists, there's no sensible reason for it to be smaller than sumOfADs
                        # (but we have seen it happen with GATK), fix it
                        $thisData[$format{"DP"}] = $sumOfADs;
                        $fixedDP++;
                        if ($verbose >= 2) {
                            warn "I $0: fix DP in: $data[0]:$data[1] $data[3] > $data[4] sample ".($i-9)." DP=$thisDP sumOfADs=$sumOfADs\n";
                        }
                    }
                    # else we will create DP later, but in any case update $thisDP
                    $thisDP = $sumOfADs;
                }
            }
            # in a non-variant block we want to use MIN_DP rather than DP
            if ((defined $format{"MIN_DP"}) && (defined $thisData[$format{"MIN_DP"}]) && ($thisData[$format{"MIN_DP"}] ne '.')) {
                $thisDP = $thisData[$format{"MIN_DP"}];
            }
            # OK we have the real depth, now filter to NOCALL if too low or undefined
            if ($thisDP < $filterParamsR->{"minDP"}) {
                push(@lineToPrint, './.') ;
                next;
            }

            # calculate AF, for fracVarReads filter
            my $af;
            my ($geno1,$geno2) = split(/\//, $thisData[$format{"GT"}]);
            if ((defined $format{"AF"}) && (defined $thisData[$format{"AF"}])) {
                # AF was already there, just reuse
                $af = $thisData[$format{"AF"}];
            }
            elsif (($geno2 != 0) && (($geno1 == 0) || ($geno1 == $geno2))) {
                # 0/x HET or x/x HV, AD should always be there
                if ((!defined $thisData[$format{"AD"}]) || ($thisData[$format{"AD"}] !~ /^[\d,]+$/)) {
                    die "E $0: GT is HET or HV but we don't have AD or AD data is blank in:\n$line\n";
                }
                my @ads = split(/,/, $thisData[$format{"AD"}]);
                # $geno2 is always the index of the VAR (thanks to sorting in cleanGT)
                my $fracVarReads = $ads[$geno2] / $thisDP ;
                # round AF to nearest float with 2 decimals
                $af = sprintf("%.2f",$fracVarReads);
            }
            else {
                # AF doesn't pre-exist and this is HR or x/y, set AF='.'
                $af = '.';
            }

            if (($af ne '.') && ($af < $filterParamsR->{"minAF"})) {
                # AF too low, change to NOCALL
                push(@lineToPrint, './.') ;
                next;
            }

            # we have correct $thisDP and $af values, apply minAD filter
            if (($af ne '.') && (sprintf("%.f", $thisDP * $af) < $filterParamsR->{"minAD"})) {
                # not enough supporting reads, change to NOCALL
                push(@lineToPrint, './.') ;
                next;
            }

            # filter strand-discordant calls: if strand-specific counts are available,
            # fix HET/HV to NOCALL when one strand is clearly HR
            # NOTE: STRELKA has strand-specific counts for the REF and each ALT allele in ADF and ADR;
            # GATK has SB, which holds strand-specific counts for the REF allele, but for the ALT alleles
            # it sums all counts. This is a GATK limitation (bug), it prevents us from examining
            # strand-discordance at multi-allelic positions, but at least we can still fix calls
            # where one strand is clearly HR
            if ($geno2 != 0) {
                # allele counts on forward and reverse strands, counts of REF allele must be first
                my @adfs = ();
                my @adrs = ();
                # STRELKA has ADF and ADR
                if ((defined $format{"ADF"}) && (defined $thisData[$format{"ADF"}]) &&
                    (defined $format{"ADR"}) && (defined $thisData[$format{"ADR"}]) &&
                    ($thisData[$format{"ADF"}] !~ /^[\.,]+$/) && ($thisData[$format{"ADR"}]  !~ /^[\.,]+$/)) {
                    (($thisData[$format{"ADF"}] =~ /^[\d,]+$/) && ($thisData[$format{"ADR"}] =~ /^[\d,]+$/)) ||
                        die "E $0: we have ADF and ADR but data is BAD in @thisData - line is $line\n";
                    @adfs = split(/,/, $thisData[$format{"ADF"}]);
                    @adrs = split(/,/, $thisData[$format{"ADR"}]);
                }
                # GATK has SB (strelka also has SB but meaning is different, it doesn't have 4 comma-separated ints)
                elsif ((defined $format{"SB"}) && (defined $thisData[$format{"SB"}]) &&
                       ($thisData[$format{"SB"}] =~ /^(\d+),(\d+),(\d+),(\d+)$/)) {
                    @adfs = ($1, $3);
                    @adrs = ($2, $4);
                }

                if (@adfs) {
                    my ($sumOfADFs, $sumOfADRs) = (0, 0);
                    foreach my $ad (@adfs) {
                        $sumOfADFs += $ad;
                    }
                    foreach my $ad (@adrs) {
                        $sumOfADRs += $ad;
                    }
                    if ((($sumOfADFs >= $filterParamsR->{"minDP"}) &&
                         ((($sumOfADFs - $adfs[0]) / $sumOfADFs) < $filterParamsR->{"minAF_STRAND"})) ||
                        (($sumOfADRs >= $filterParamsR->{"minDP"}) &&
                         ((($sumOfADRs - $adrs[0]) / $sumOfADRs) < $filterParamsR->{"minAF_STRAND"}))) {
                        # one of the strands is a clear HR, change to NOCALL
                        $discordant++;
                        if ($verbose >= 2) {
                            # warn with chrom pos ref > alts sample thisData
                            warn "I $0: strand-discordant->NOCALL, $data[0]:$data[1] $data[3] > $data[4] sample ".($i-9)." $thisData\n";
                        }
                        push(@lineToPrint, './.') ;
                        next;
                    }
                }
            }

            # we have $thisDP and $af , fix blatantly wrong calls
            if (($thisDP >= $filterParamsR->{"minDP_HV"}) && ($geno1 == 0) &&
                ($af ne '.') && ($af >= $filterParamsR->{"minAF_HV"})) {
                # change to HV
                $thisData[$format{"GT"}] = "$geno2/$geno2";
                $fixedToHV++;
                if ($verbose >= 2) {
                    # warn with chrom pos ref > alts sample dp af
                    warn "I $0: fix to HV, $data[0]:$data[1] $data[3] > $data[4] sample ".($i-9)." DP=$thisDP AF=$af\n";
                }
            }
            if (($thisDP >= $filterParamsR->{"minDP_HET"}) && ($geno1 != 0) && ($af ne '.') && 
                ($af >= $filterParamsR->{"minAF_HET"}) && ($af <= $filterParamsR->{"maxAF_HET"})) {
                # change to HET
                $thisData[$format{"GT"}] = "0/$geno2";
                $fixedToHET++;
                if ($verbose >= 2) {
                    # warn with chrom pos ref > alts sample dp af
                    warn "I $0: fix to HET, $data[0]:$data[1] $data[3] > $data[4] sample ".($i-9)." DP=$thisDP AF=$af\n";
                }
            }

            # other filters could go here

            # OK data passed all filters, add/move fields (AF, DP) if needed, careful
            # with order of splices!
            # we need to first remove pre-existing values starting at the end, then insert
            # values (new or pre-existing) at indexes 1 and 2 in correct order
            if ((defined $format{"AF"}) && (defined $format{"DP"})) {
                # both pre-exist...
                if ($format{"AF"} < $format{"DP"}) {
                    # DP was last...
                    if ($format{"DP"} > 2) {
                        # but FORMAT wasn't GT:AF:DP:... , need to splice out old DP first
                        (defined $thisData[$format{"DP"}]) && splice(@thisData, $format{"DP"}, 1);
                        # also move AF if it's not in correct position
                        if ($format{"AF"} > 1) {
                            (defined $thisData[$format{"AF"}]) && splice(@thisData, $format{"AF"}, 1);
                            splice(@thisData, 1, 0, $af);
                        }
                        # now insert DP where it belongs
                        splice(@thisData, 2, 0, $thisDP);
                    }
                    # else format already started with GT:AF:DP => noop
                }
                else {
                    # DP came before AF, splice them both out starting with AF
                    (defined $thisData[$format{"AF"}]) && splice(@thisData, $format{"AF"}, 1);
                    (defined $thisData[$format{"DP"}]) && splice(@thisData, $format{"DP"}, 1);
                    # and insert them both back where they belong
                    splice(@thisData, 1, 0, $af);
                    splice(@thisData, 2, 0, $thisDP);
                }
            }
            else {
                # at most one pre-existing field, splice it out
                if (defined $format{"AF"}) {
                    (defined $thisData[$format{"AF"}]) && splice(@thisData, $format{"AF"}, 1);
                }
                elsif (defined $format{"DP"}) {
                    (defined $thisData[$format{"DP"}]) && splice(@thisData, $format{"DP"}, 1);
                }
                # and insert them both where they belong
                splice(@thisData, 1, 0, $af);
                splice(@thisData, 2, 0, $thisDP);
            }

            push(@lineToPrint, join(':',@thisData));

            if ($keepHR || ($thisData[$format{"GT"}] ne '0/0')) {
                $keepLine = 1;
            }

            # remember any called ALT allele
            ($geno1 > 0) && ($altsCalled[$geno1 - 1] = 1);
            ($geno2 > 0) && ($altsCalled[$geno2 - 1] = 1);
        }
        
        # done parsing $line
        if ($keepLine) {
            # remove any uncalled ALTs and fix DATA accordingly
            &removeUncalledALTs(\@lineToPrint, \@altsCalled);
            # normalize REF + remaining ALTs
            &normalizeVariants(\@lineToPrint);

            # deal with @prevToPrint
            if (! @prevToPrint) {
                # first line of batch, just save it
                @prevToPrint = @lineToPrint;
            }
            elsif ($prevToPrint[0] ne $lineToPrint[0]) {
                # different chroms: print prev and save line
                print $outFH join("\t", @prevToPrint)."\n";
                @prevToPrint = @lineToPrint;
            }
            elsif ($prevToPrint[1] == $lineToPrint[1]) {
                # same chrom, same POS
                if (($prevToPrint[4] eq '.') || ($prevToPrint[4] eq '<NON_REF>') || ($prevToPrint[4] eq '<*>')) {
                    # prevToPrint was HR line at same POS as $line, ignore prev and save line
                    @prevToPrint = @lineToPrint;
                }
                elsif (($lineToPrint[4] eq '.') || ($lineToPrint[4] eq '<NON_REF>') || ($lineToPrint[4] eq '<*>')) {
                    # current is HR line at same POS as $prevToPrint, ignore current ie NOOP
                }
                else {
                    # prev and current are both non-HR at same POS, strange but just 
                    # print prev and save current
                    print $outFH join("\t", @prevToPrint)."\n";
                    @prevToPrint = @lineToPrint;
                }
            }
            else {
                # same chrom, different POS
                if ($prevToPrint[1] > $lineToPrint[1]) {
                    # prev actually comes after current, switch them
                    my @tmpLine = @prevToPrint;
                    @prevToPrint = @lineToPrint;
                    @lineToPrint = @tmpLine;
                }
                # whether we switched or not, processing is the same:
                # if prev was a non-var block ending at current POS, decrement END=
                my $thisPos = $lineToPrint[1];
                my $prevEnd = $thisPos - 1;
                $prevToPrint[7] =~ s/END=$thisPos;/END=$prevEnd;/;
                # whether we substituted or not, print prev and save current
                print $outFH join("\t", @prevToPrint)."\n";
                @prevToPrint = @lineToPrint;
            }
        }
        # else this line is discarded -> NOOP
    }
    # print last line if needed
    (@prevToPrint) && (print $outFH join("\t", @prevToPrint)."\n");
    # INFO with number of fixed calls in this batch, we don't care that this comes
    # out of order to stderr but don't log if we already printed each fixed call
    if ($verbose == 1) {
        ($fixedToHV) && (warn "I $0: fixed $fixedToHV calls from HET to HV\n");
        ($fixedToHET) && (warn "I $0: fixed $fixedToHET calls from HV to HET\n");
        ($fixedDP) && (warn "I $0: fixed $fixedDP DP values to sumOfADs (was larger)\n");
        ($discordant) && (warn "I $0: fixed $discordant strand-discordant calls to NOCALL\n");
    }
}

###############
# clean up GTs:
# args: a GT string, the alleleNum of the '*' allele (or -1 if it's not present)
# returns a "cleaned up" version of the GT: unphased, biallelic, sorted
sub cleanGT {
    (@_ == 2) ||die "E $0: cleanGT needs 2 args.\n";
    my ($gt, $starNum) = @_;
    
    # Strelka and GATK make some phased calls sometimes, homogenize as unphased
    $gt =~ s~\|~/~ ;
    # Strelka makes some hemizygous calls as 'x' (eg when the position
    # is in a HET deletion), makes sense but still, homogenize as HOMO
    $gt =~ s~^(\d+)$~$1/$1~;
    # grab geno
    my ($geno1,$geno2) = split(/\//, $gt);
    ((defined $geno1) && (defined $geno2)) ||
        die "E $0: a sample's genotype cannot be split: $gt\n";
    # GATK hemizygous calls (eg under a HET DEL) appear as x/* or */x, fix to x/x
    if ($geno2 == $starNum) {
        # */* shouldn't exist (replaced by ./. and skipped before calling &cleanGT)
        ($geno1 == $starNum) &&
            die "E $0: don't call this sub with genotype */* , just skip these useless calls\n"; 
        $geno2 = $geno1;
    }
    elsif ($geno1 == $starNum) {
        $geno1 = $geno2;
    }
    # make sure alleles are in sorted order
    if ($geno2 < $geno1) {
        my $genot = $geno1;
        $geno1 = $geno2;
        $geno2 = $genot;
    }
    # OK, return clean GT
    return("$geno1/$geno2");
}


###############
# removeUncalledALTs, args:
# - arrayref, tab-splitted VCF line
# - arrayref of ALT indexes that were called in at least one sample
#
# -> discard any uncalled ALTs from the ALT column (except <NON_REF> and <*>, which we
#    always keep if present), set to '.' if there are no more ALTs
# -> adjust every GT (new ALT indexes)
# -> discard AD/ADF/ADR / VAF / PL values for removed ALTs
#
# Modifies the VCF line in-place and doesn't return anything.
sub removeUncalledALTs {
    (@_ == 2) ||die "E $0: removeUncalledALTs needs 2 args.\n";
    my ($lineR, $altsCalledR) = @_;

    my @alts = split(/,/,$lineR->[4]);
    my $newAlts = "";
    # $old2new[$i] is the new alleleNum of allele $i (for adjusting GT)
    # REF==0 stays 0
    my @old2new = (0);
    my $nextAllNum = 1;
    foreach my $i (0..$#$altsCalledR) {
        ($altsCalledR->[$i]) || next;
        $newAlts .= "$alts[$i],";
        $old2new[$i+1] = $nextAllNum++;
    }
    if (($alts[$#alts] eq '<NON_REF>') || ($alts[$#alts] eq '<*>')) {
        ($old2new[$#alts+1]) &&
            die "E $0 in removeUncalledALTs: it seems <NON_REF> or <*> was called? impossible!\n".join("\t",@$lineR)."\n";
        $newAlts .= $alts[$#alts];
        $old2new[$#alts+1] = $nextAllNum++;
    }
    elsif ($newAlts) {
        # remove trailing comma
        chop($newAlts);
    }
    else {
        $newAlts = '.';
    }

    # if ALTs didn't change, return immediately
    ($lineR->[4] eq $newAlts) && return();
    # otherwise, start working
    $lineR->[4] = $newAlts;

    # %format: key is a FORMAT key (eg DP), value is the index of that key in FORMAT
    my %format;
    {
        my @format = split(/:/, $lineR->[8]);
        foreach my $i (0..$#format) {
            $format{$format[$i]} = $i ;
        }
    }

    # data
    foreach my $i (9..$#$lineR) {
        my @thisData = split(/:/, $lineR->[$i]) ;
        # GT
        $thisData[0] =~ s~^(\d+)/(\d+)$~$old2new[$1]/$old2new[$2]~;
        # AD, ADF, ADR
        foreach my $fkey ("AD", "ADF", "ADR") {
            if (($format{$fkey}) && ($thisData[$format{$fkey}])) {
                my @ad = split(/,/, $thisData[$format{$fkey}]);
                my $adNew = $ad[0]; # always keep AD* for REF
                foreach my $alNum (1..$#old2new) {
                    (defined $old2new[$alNum]) && ($adNew .= ",$ad[$alNum]");
                }
                $thisData[$format{$fkey}] = $adNew;
            }
        }
        # VAF: silimar to AD except ther's no value for REF
        foreach my $fkey ("VAF") {
            if (($format{$fkey}) && ($thisData[$format{$fkey}])) {
                my @vaf = split(/,/, $thisData[$format{$fkey}]);
                my $vafNew = "";
                foreach my $alNum (1..$#old2new) {
                    (defined $old2new[$alNum]) && ($vafNew .= "$vaf[$alNum-1],");
                }
                # remove trailing ','
                chop($vafNew);
                $thisData[$format{$fkey}] = $vafNew;
            }
        }
        # PL
        if (($format{"PL"}) && ($thisData[$format{"PL"}])) {
            # The VCF spec says the PL for x/y genotype is at index x + y*(y+1)/2
            my @PLs = split(/,/, $thisData[$format{"PL"}]);
            my @newPLs;
            # $badPLs for Strelka bug where sometimes PL doesn't have correct number of values
            my $badPLs = 0;
            foreach my $x (0..$#old2new) {
                (defined $old2new[$x]) || next;
                foreach my $y ($x..$#old2new) {
                    (defined $old2new[$y]) || next;
                    # alleles $x and $y still exist, grab PL value and save it where it belongs
                    my $plSource = $x + $y * ($y+1) / 2;
                    my $plDest = $old2new[$x] + $old2new[$y] * ($old2new[$y]+1) / 2;
                    # $PLs[$plSource] should always exist according to spec, but Strelka has
                    # a bug where sometimes values are missing, and we can't know which 
                    # genotype the existing PLs were for...
                    # IOW in these cases the PL string really can't be interpreted!
                    # so we flag it here and then replace the whole PL value with comma-separated '.'
                    if (defined $PLs[$plSource]) {
                        $newPLs[$plDest] = $PLs[$plSource];
                    }
                    else {
                        $newPLs[$plDest] = '.';
                        $badPLs = 1;
                    }
                }
            }
            if ($badPLs) {
                # wrong number of PL values in Strelka file, replace all values with '.'
                $thisData[$format{"PL"}] = '.';
                $thisData[$format{"PL"}] .= ",." x $#newPLs ; # we put one '.' already, need $# more
            }
            else {
                $thisData[$format{"PL"}] = join(',', @newPLs);
            }
        }
        # save updated data
        $lineR->[$i] = join(':', @thisData);
    }

    # ALL DONE, @$lineR has been updated
}


###############
# normalizeVariants, arg:
# - arrayref, tab-splitted VCF line
#
# Perform basic normalization (without left-alignment) of REF+ALTs:
#  * remove bases present at the end of REF and all ALTs;
#  * remove bases present at the start of REF and all ALTs, and increase POS accordingly
#
# Modifies the VCF line in-place and doesn't return anything.
sub normalizeVariants {
    (@_ == 1) ||die "E $0: normalizeVariants needs 1 arg.\n";
    my ($lineR) = @_;

    my $ref = $lineR->[3];
    # most REFs are a single base => cannot be normalized -> test first
    (length($ref) >= 2) || return();

    my @alts = split(/,/,$lineR->[4]);
    # never normalize <NON_REF>, * or <*> (the DV equivalent of gatk's <NON_REF>) : if they are here,
    # store their indexes in @alts and splice them out (trick: start from the end)
    my ($nonrefi,$stari,$dvStari) = (-1,-1,-1);
    foreach my $i (reverse(0..$#alts)) {
        if ($alts[$i] eq '<NON_REF>') {
            $nonrefi = $i;
            splice(@alts,$i,1);
        }
        elsif ($alts[$i] eq '<*>') {
            $dvStari = $i;
            splice(@alts,$i,1);
        }
        elsif ($alts[$i] eq '*') {
            $stari = $i;
            splice(@alts,$i,1);
        }
    }

    # 1. if length >= 2 for REF and all ALTS, and if REF and all ALTs have 
    #    common ending bases, remove them (keeping at least 1 base everywhere).
    while ($ref =~ /\w(\w)$/) {
        # ref has at least 2 chars
        my $lastRef = $1;
        my $removeLast = 1;
        foreach my $alt (@alts) {
            if ($alt !~ /\w$lastRef$/) {
                # this alt is length one or doesn't end with $lastRef
                $removeLast = 0;
                last;
            }
        }
        if ($removeLast) {
            # OK remove last base from REF and all @alts
            ($ref =~ s/$lastRef$//) || 
                die "E $0: WTF can't remove $lastRef from end of $ref\n";
            foreach my $i (0..$#alts) {
                ($alts[$i] =~ s/$lastRef$//) || 
                    die "E $0: WTF can't remove $lastRef from end of alt $i == $alts[$i]\n";
            }
        }
        else {
            # can't remove $lastRef, get out of while loop
            last;
        }
    }

    # 2. if length >= 2 for REF and all ALTS, and if REF and all ALTs have 
    #    common starting bases, remove them (keeping at least 1 base everywhere)
    #    and adjust POS.
    while ($ref =~ /^(\w)\w/) {
        my $firstRef = $1;
        my $removeFirst = 1;
        foreach my $alt (@alts) {
            if ($alt !~ /^$firstRef\w/) {
                $removeFirst = 0;
                last;
            }
        }
        if ($removeFirst) {
            ($ref =~ s/^$firstRef//) || 
                die "E $0: WTF can't remove $firstRef from start of $ref\n";
            foreach my $i (0..$#alts) {
                ($alts[$i] =~ s/^$firstRef//) || 
                    die "E $0: WTF can't remove $firstRef from start of alt $i == $alts[$i]\n";
            }
            $lineR->[1]++;
        }
        else {
            last;
        }
    }

    # place <NON_REF> and/or * or <*> back where they belong: need to splice
    # in correct order, smallest index first
    # NOTE: dvStari (deepVariant only) and stari/nonrefi (GATK/elPrep) are exclusive
    if ($stari != -1) {
        if ($nonrefi == -1) {
            splice(@alts, $stari, 0, '*');
        }
        elsif ($nonrefi > $stari) {
            splice(@alts, $stari, 0, '*');
            splice(@alts, $nonrefi, 0, '<NON_REF>');
        }
        else {
            # nonref needs to be spliced back in first, then *
            splice(@alts, $nonrefi, 0, '<NON_REF>');
            splice(@alts, $stari, 0, '*');
        }
    }
    elsif ($nonrefi != -1) {
        splice(@alts, $nonrefi, 0, '<NON_REF>');
    }
    elsif ($dvStari != -1) {
        splice(@alts, $dvStari, 0, '<*>');
    }

    $lineR->[3] = $ref;
    $lineR->[4] = join(',',@alts);
}


###############
# this function waits for flagfiles to be created and "eats" the 
# corresponding tmpFiles in order, starting at 1.
# "eating" means print lines to stdout and remove the tmpfiles.
# we also watch for $tmpOutLast, a file that will tell us
# the last batch number to wait for
sub eatTmpFiles {
    (@_ == 1) || die "E $0: eatTmpFiles needs 1 arg.\n";
    my ($tmpDir) = @_;

    # NOTE: all tmp filenames (eg $tmpOut) are hard-coded here and 
    # MUST MATCH those created by the main thread.

    # when created, $tmpOutLast will contain the number of the last batch
    my $tmpOutLast = "$tmpDir/lastBatch";
    # $lastBatch remains undefined until we read it from $tmpOutLast
    my $lastBatch;

    # next batch to eat
    my $nextBatch = 1;

    while(1) {
        my $tmpOutFlag = "$tmpDir/$nextBatch.done";

        if (-e $tmpOutFlag) {
            # next batch of tmp files are ready
            my $tmpOut = "$tmpDir/$nextBatch.vcf";
            open (IN, $tmpOut) || 
                die "E $0: in eatTmpFiles, flagfile $tmpOutFlag exists but cant read tmpFile $tmpOut: $!\n";
            while(<IN>) {
                print $_;
            }
            close(IN);
            (unlink($tmpOut,$tmpOutFlag) == 2) ||
                die "E $0: in eatTmpFiles, done with tmpFile $tmpOut and flagfile $tmpOutFlag but cannot unlink them: $!\n";
            # progress log: one INFO message every 10 batches
            if (! $nextBatch % 10) {
                my $now = strftime("%F %T", localtime);
                warn "I $now: $0 - done processing batch $nextBatch\n";
            }
            $nextBatch++;
            next;
        }

        elsif ((-e $tmpOutLast) && (! -z $tmpOutLast)) {
            open (IN, $tmpOutLast) || 
                die "E $0: in eatTmpFiles, cannot open tmpOutLast $tmpOutLast although it exists: $!\n";
            $lastBatch = <IN>;
            chomp($lastBatch);
            close(IN);
            unlink($tmpOutLast) || 
                die "E $0: in eatTmpFiles, cannot unlink tmpOutLast $tmpOutLast: $!\n";
            next;
        }

        elsif ((defined $lastBatch) && ($lastBatch < $nextBatch)) {
            # all done, return so this process can finish
            return();
        }

        else {
            # wait a few seconds before looking again
            sleep(2);
            next;
        }
    }
}

