#!/usr/bin/env perl

use strict;

my $usage = "\n\tUSAGE: $0 [sambamba_flagstat_file] [rnaseqc metrics.tsv]\n\n";

## PARSE INPUTS

my $flagstat_file;
my $rnaseqc_file;

$flagstat_file = shift or die "ERROR: missing \"sambamba_flagstat_file\"\n$usage";
$rnaseqc_file = shift or die "ERROR: missing \"rnaseqc_file\"\n$usage";

## DEFINE name translations
my %flagstat_translate = (
  # RNAseQC
  "3' Norm" => "threePNorm",
  "5' Norm" => "fivePNorm",
  "Alternative Aligments" => "alternativeAlignments",
  "Base Mismatch Rate" => "baseMismatchRate",
  "Chimeric Pairs" => "chimericPairs",
  "Cumul. Gap Length" => "cumulGapLength",
  "Duplication Rate of Mapped" => "duplicatesRate",
  "End 1 % Sense" => "end1PercentageSense",
  "End 1 Antisense" => "end1Antisense",
  "End 1 Mapping Rate" => "end1MappingRate",
  "End 1 Mismatch Rate" => "end1MismatchRate",
  "End 1 Sense" => "end1Sense",
  "End 2 % Sense" => "end2PercentageSense",
  "End 2 Antisense" => "end2Antisense",
  "End 2 Mapping Rate" => "end2MappingRate",
  "End 2 Mismatch Rate" => "end2MismatchRate",
  "End 2 Sense" => "end2Sense",
  "Estimated Library Size" => "estimatedLibrarySize",
  "Exonic Rate" => "exonicRate",
  "Expression Profiling Efficiency" => "expressionProfilingEfficiency",
  "Failed Vendor QC Check" => "failedVendorQCCheck",
  "Fragment Length Mean" => "insertSizeMean",
  "Fragment Length StdDev" => "insertSizeSD",
  "Gap %" => "gapPercentage",
  "Genes Detected" => "genesDetected",
  "Intergenic Rate" => "intergenicRate",
  "Intragenic Rate" => "intragenicRate",
  "Intronic Rate" => "intronicRate",
  "Mapped" => "mapped",
  "Mapped Pairs" => "mappedPairs",
  "Mapped Unique" => "mappedUnique",
  "Mapped Unique Rate of Total" => "mappedUniqueRateOfTotal",
  "Mapping Rate" => "mappingRate",
  "Mean CV" => "meanCV",
  "Mean Per Base Cov." => "meanPerBaseCov",
  "No. Covered 5'" => "noCovered5P",
  "Num. Gaps" => "numGaps",
  "Read Length" => "readLength",
  "Split Reads" => "splitReads",
  "Total Purity Filtered Reads Sequenced" => "totalPurityFilteredReadsSequenced",
  "Transcripts Detected" => "transcriptsDetected",
  "Unique Rate of Mapped" => "uniqueRateofMapped",
  "Unpaired Reads" => "unpairedReads",
  #"Note" => "note",
  #"Sample" => "sample",
  "rRNA" => "rRNAReads",
  "rRNA rate" => "rRNARate",
  # flagstats
  "in total (QC-passed reads + QC-failed reads)" => "totalReadCounter",
  "secondary" => "secondaryAlignments",
  "supplementary" => "supplementaryAlignments",
  "duplicates" => "duplicates",
  "mapped" => "totalMappedReadCounter",
  "paired in sequencing" => "pairedInSequencing",
  "read1" => "mappedRead1",
  "read2" => "mappedRead2",
  "properly paired" => "properlyPaired",
  "with itself and mate mapped" => "withItselfAndMateMapped",
  "singletons" => "singletons",
  "with mate mapped to a different chr" => "withMateMappedToDifferentChr",
  "with mate mapped to a different chr (mapQ>=5)" => "withMateMappedToDifferentChrMaq"
);

## RNA-SeQC 2 writes a vertical "name<TAB>value" metrics.tsv with partly renamed metrics.
## Translate them to the RNA-SeQC 1 names above so the JSON keys stay the same.
my %rnaseqc2_to_1 = (
  "Duplicate Rate of Mapped" => "Duplication Rate of Mapped",
  "Base Mismatch" => "Base Mismatch Rate",
  "Alternative Alignments" => "Alternative Aligments",
  "Failed Vendor QC" => "Failed Vendor QC Check",
  "Mapped Reads" => "Mapped",
  "Mapped Unique Reads" => "Mapped Unique",
  "Total Mapped Pairs" => "Mapped Pairs",
  "Estimated Library Complexity" => "Estimated Library Size",
  "Average Fragment Length" => "Fragment Length Mean",
  "Fragment Length Std" => "Fragment Length StdDev",
  "rRNA Reads" => "rRNA",
  "rRNA Rate" => "rRNA rate",
  "Unique Mapping, Vendor QC Passed Reads" => "Total Purity Filtered Reads Sequenced",
);
# RNA-SeQC 2 reports sense *rates* (0-1); RNA-SeQC 1 reported percentages
my %rnaseqc2_percent = (
  "End 1 Sense Rate" => "End 1 % Sense",
  "End 2 Sense Rate" => "End 2 % Sense",
);

## parse RNAseQC file

my %json;

open (my $rnaseqc_fh, "<$rnaseqc_file") or die "ERROR: cannot open file \"$rnaseqc_file\"\n$usage";
my @rnaseqc_lines = <$rnaseqc_fh>;
close($rnaseqc_fh);
chomp(@rnaseqc_lines);

my %rnaseqc;   # RNA-SeQC 1 metric name => value
if (scalar(@rnaseqc_lines) > 2 && $rnaseqc_lines[0] =~ /^Sample\t[^\t]*$/){
  # RNA-SeQC 2: one "name<TAB>value" per line
  my %v2;
  foreach my $line (@rnaseqc_lines){
    my ($name, $value) = split /\t/, $line, 2;
    next unless defined $value;
    $v2{$name} = $value;
  }
  foreach my $name (keys %v2){
    if (defined $rnaseqc2_to_1{$name}){
      $rnaseqc{$rnaseqc2_to_1{$name}} = $v2{$name};
    } elsif (defined $rnaseqc2_percent{$name}){
      $rnaseqc{$rnaseqc2_percent{$name}} = ($v2{$name} =~ /^-?[\d.]+(e-?\d+)?$/i) ? 100 * $v2{$name} : $v2{$name};
    } else {
      $rnaseqc{$name} = $v2{$name};
    }
  }
  # derived metric that RNA-SeQC 1 reported directly
  if ($v2{"Mapped Unique Reads"} && $v2{"Unique Mapping, Vendor QC Passed Reads"}){
    $rnaseqc{"Mapped Unique Rate of Total"} = $v2{"Mapped Unique Reads"} / $v2{"Unique Mapping, Vendor QC Passed Reads"};
  }
} else {
  # RNA-SeQC 1: header line + value line
  my @rna_header = split "\t", $rnaseqc_lines[0];
  my @rna_value  = split "\t", $rnaseqc_lines[1];
  die "ERROR: RNAseQC header not same length as values (".(scalar(@rna_header))." vs ".(scalar(@rna_value)).")\n" if ((scalar(@rna_header)) ne (scalar(@rna_value)));
  for (my $i=0; $i < (scalar(@rna_header)); $i++){
    $rnaseqc{$rna_header[$i]} = $rna_value[$i];
  }
}

my @unrecognised;
foreach my $name (sort keys %rnaseqc){
  next if $name eq "Sample";
  next if $name eq "Note";
  if (defined ($flagstat_translate{$name})){
    $json{$flagstat_translate{$name}} = $rnaseqc{$name};
  } else {
    push @unrecognised, $name;
  }
}
warn "INFO: RNAseQC metrics without a JSON key (not exported): ".join(", ", map { "\"$_\"" } @unrecognised)."\n" if @unrecognised;

# parse flagstat file

open (my $flag_fh, "<$flagstat_file") or die "ERROR: cannot open file \"$flagstat_file\"\n$usage";

while (<$flag_fh>){
  chomp;
  if (/^(\d+) \+ (\d+) (.*?) \((\d.*?):(.*?)\)$/){
    $json{$flagstat_translate{$3}}=$1;
    my $percentage_value = $4;
    chop $percentage_value;
    $json{$flagstat_translate{$3}."Percentage"} = $percentage_value;
  }
  elsif(/^(\d+) \+ (\d+) (in total .*)$/){      # special case for total/vendor failed reads
    $json{$flagstat_translate{$3}}=$1;          # special case for total/vendor failed reads
    $json{"qcFailedReads"}=$2;                  # special case for total/vendor failed reads
  }                                             # special case for total/vendor failed reads
  elsif(/^(\d+) \+ (\d+) (.*?)$/){
    $json{$flagstat_translate{$3}}=$1;
  }
  else{
    warn "WARNING: unrecognised flagstat line: \"$_\"... skipping\n";
  }
}

close($flag_fh);

## json file

my @entries;
foreach my $key (sort keys %json){
  next if ($key eq "" || !defined $json{$key} || $json{$key} eq "" || $json{$key} =~ /^-?nan$/i);
  my $value = $json{$key};
  $value = "\"$value\"" unless $value =~ /^-?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$/;
  push @entries, "    \"$key\": $value";
}
print "{\n  \"all\": {\n".join(",\n", @entries)."\n  }\n}\n";
