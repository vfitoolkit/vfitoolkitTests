#!/usr/bin/perl
# ParamsCellSweep.pl -- pass return-function-style parameters to the ReturnFnMatrix builders as a
# CELL instead of a numeric vector. Behaviour-preserving cleanup, no new features.
#
# Usage:   perl ParamsCellSweep.pl [--dry-run] <path-to-VFIToolkit-matlab>
#
# What it changes (every .m file under the root, .git excluded):
#   S1  Dynasty: ReturnFnParamsVec=[jj;CreateVectorFromParams(Parameters, ReturnFnParamNames,jj)];
#                -> ReturnFnParamsCell=[{jj}, CreateCellFromParams(Parameters, ReturnFnParamNames,jj)];
#   S2  ReturnFnParamsVec=CreateVectorFromParams(Parameters, ReturnFnParamNames...  (any index form)
#                -> ReturnFnParamsCell=CreateCellFromParams(Parameters, ReturnFnParamNames...
#   S3  same for TemptationFnParamsVec / TemptationFnParamNames (GulPesendorfer; these vectors are
#       passed to the very same builders, so they must become cells too)
#   S4  delete the builders' unpacking line  ReturnFnParamsCell=num2cell(ReturnFnParamsVec)';
#   S5  rename ReturnFnParamsVec -> ReturnFnParamsCell and TemptationFnParamsVec -> TemptationFnParamsCell
#       everywhere (word-bounded), EXCEPT in CreateReturnToExitFnMatrix_Case1_Disc.m, whose input
#       is the numeric ReturnToExitFnParamsVec of endogenousexit=1 and is left alone.
#   S6  residual asset: rprimeFnParamsVec -> rprimeFnParamsCell (built by CreateCellFromParams) in
#       every file that uses it (all of them pass it to the two rprimeFnMatrix functions), and CreaterprimePolicyResidualAsset_Case1.m takes the cell as is
#       instead of building one in a loop.
#   S7  endogenousexit=2: ValueFnIter_InfHorz_EndogExit2.m passes ReturnToExitFnParams to
#       CreateReturnFnMatrix_Disc, so it becomes ReturnToExitFnParamsCell there (and only there;
#       ValueFnIter_InfHorz_EndogExit.m keeps its numeric vector for the exit builders).
#
# It does NOT touch SubCodes/ParameterStructure/ (CreateCellFromParams, CreateVectorFromParams,
# CreateAgeMatrixFromParams are edited by hand), fastOLG (ReturnFnParamsAgeMatrix), discount factors,
# FnsToEvaluate, or anything else that uses CreateVectorFromParams.
#
# Idempotent: on an already-swept tree every count is zero and the post-checks still pass.
# Files are read and written as raw bytes (many toolkit files contain non-ASCII characters).
# A file is rewritten only if its contents changed.

use strict;
use warnings;
use File::Find;

my $dryrun = 0;
my @args = grep { if ($_ eq '--dry-run') { $dryrun = 1; 0 } else { 1 } } @ARGV;
die "Usage: perl ParamsCellSweep.pl [--dry-run] <path-to-VFIToolkit-matlab>\n" unless @args == 1;
my $root = $args[0];
$root =~ s{/+$}{};
die "Not a directory: $root\n" unless -d $root;
die "Does not look like VFIToolkit-matlab (no ReturnFnMatrix/ folder): $root\n" unless -d "$root/ReturnFnMatrix";

my @files;
find({ wanted => sub {
            if ($_ eq '.git') { $File::Find::prune = 1; return; }
            push @files, $File::Find::name if /\.m$/ && -f $_;
        }, no_chdir => 0 }, $root);
@files = sort @files;

my %count = map { $_ => 0 } qw(S1 S2 S3 S4 S5_Return S5_Temptation S6_build S6_rename S6_loop S7_build S7_rename);
my %filesChanged;

my $exitBuilder = 'ValueFnIter/InfHorz/EndogenousExit/CreateReturnToExitFnMatrix/CreateReturnToExitFnMatrix_Case1_Disc.m';
my $exit2File = 'ValueFnIter/InfHorz/EndogenousExit/ValueFnIter_InfHorz_EndogExit2.m';
my $rprimeLoopFile = 'SubCodes/rprimeFnMatrix/CreaterprimePolicyResidualAsset_Case1.m';

# The exact loop in CreaterprimePolicyResidualAsset_Case1.m (after the S6 rename). Its scalar check
# never fired on a numeric vector (rprimeFnParamsVec(ii) is always 1x1), so dropping it changes nothing.
my $rprimeLoop = "ParamCell=cell(length(rprimeFnParamsCell),1);\n"
               . "for ii=1:length(rprimeFnParamsCell)\n"
               . "    if size(rprimeFnParamsCell(ii))~=[1,1]\n"
               . "        error('Using GPU for the return fn does not allow for any of aprimeFn parameters to be anything but a scalar')\n"
               . "    end\n"
               . "    ParamCell(ii,1)={rprimeFnParamsCell(ii)};\n"
               . "end\n";
my $rprimeLoopNew = "ParamCell=rprimeFnParamsCell;\n";

for my $path (@files) {
    (my $rel = $path) =~ s{^\Q$root\E/}{};
    next if $rel =~ m{^SubCodes/ParameterStructure/};

    open(my $fh, '<:raw', $path) or die "Cannot read $path: $!\n";
    local $/;
    my $orig = <$fh>;
    close $fh;
    my $s = $orig;
    my $n;

    # S1 Dynasty (before S2, which would not match it anyway, and before S5)
    $n = ($s =~ s/ReturnFnParamsVec=\[jj;CreateVectorFromParams\(Parameters, ReturnFnParamNames,jj\)\];/ReturnFnParamsCell=[{jj}, CreateCellFromParams(Parameters, ReturnFnParamNames,jj)];/g);
    $count{S1} += $n;

    # S2, S3: keep the original spacing, swap the two tokens
    $n = ($s =~ s/\bReturnFnParamsVec(\s*=\s*)CreateVectorFromParams\((\s*Parameters\s*,\s*ReturnFnParamNames\b)/ReturnFnParamsCell$1CreateCellFromParams($2/g);
    $count{S2} += $n;
    $n = ($s =~ s/\bTemptationFnParamsVec(\s*=\s*)CreateVectorFromParams\((\s*Parameters\s*,\s*TemptationFnParamNames\b)/TemptationFnParamsCell$1CreateCellFromParams($2/g);
    $count{S3} += $n;

    # S4: delete the whole unpacking line
    $n = ($s =~ s/^[ \t]*ReturnFnParamsCell[ \t]*=[ \t]*num2cell\(ReturnFnParamsVec\)'[ \t]*;[ \t]*\r?\n//mg);
    $count{S4} += $n;

    # S5: renames
    if ($rel ne $exitBuilder) {
        $n = ($s =~ s/\bReturnFnParamsVec\b/ReturnFnParamsCell/g);
        $count{S5_Return} += $n;
        $n = ($s =~ s/\bTemptationFnParamsVec\b/TemptationFnParamsCell/g);
        $count{S5_Temptation} += $n;
    }

    # S6: residual asset
    {
        $n = ($s =~ s/\brprimeFnParamsVec(\s*=\s*)CreateVectorFromParams\((\s*Parameters\s*,\s*rprimeFnParamNames\b)/rprimeFnParamsCell$1CreateCellFromParams($2/g);
        $count{S6_build} += $n;
        $n = ($s =~ s/\brprimeFnParamsVec\b/rprimeFnParamsCell/g);
        $count{S6_rename} += $n;
        if ($rel eq $rprimeLoopFile) {
            my $i = index($s, $rprimeLoop);
            if ($i >= 0) {
                substr($s, $i, length($rprimeLoop)) = $rprimeLoopNew;
                $count{S6_loop}++;
            }
        }
    }

    # S7: endogenousexit=2
    if ($rel eq $exit2File) {
        $n = ($s =~ s/\bReturnToExitFnParamsVec(\s*=\s*)CreateVectorFromParams\((\s*Parameters\s*,\s*ReturnToExitFnParamNames\b)/ReturnToExitFnParamsCell$1CreateCellFromParams($2/g);
        $count{S7_build} += $n;
        $n = ($s =~ s/\bReturnToExitFnParamsVec\b/ReturnToExitFnParamsCell/g);
        $count{S7_rename} += $n;
    }

    if ($s ne $orig) {
        $filesChanged{$rel} = 1;
        unless ($dryrun) {
            my $mode = (stat($path))[2] & 07777;
            open(my $out, '>:raw', $path) or die "Cannot write $path: $!\n";
            print $out $s;
            close $out;
            chmod $mode, $path;
        }
    }
}

printf "%s: %d .m files scanned, %d %s\n", ($dryrun ? 'DRY RUN' : 'APPLIED'), scalar(@files),
    scalar(keys %filesChanged), ($dryrun ? 'would change' : 'changed');
for my $k (sort keys %count) { printf "  %-14s %6d\n", $k, $count{$k}; }

# Exact-count steps: each must be either its expected count (first run) or zero (already swept).
my %expected = (S1 => 3, S4 => 29, S6_loop => 1, S7_build => 1);
my $bad = 0;
for my $k (sort keys %expected) {
    if ($count{$k} != $expected{$k} && $count{$k} != 0) {
        print "COUNT MISMATCH: $k is $count{$k}, expected $expected{$k} (or 0 on an already-swept tree)\n";
        $bad++;
    }
}

# Post-checks ignore comment lines (a line whose first non-blank character is %).
# Post-checks read the files on disk, so they only mean something after a real run.
if ($dryrun) {
    print(($bad ? "DRY RUN: COUNT CHECKS FAILED\n" : "DRY RUN: count checks passed (post-checks need a real run)\n"));
    exit($bad ? 1 : 0);
}
my @checks = (
    [ 'ReturnFnParamsVec',                                   qr/\bReturnFnParamsVec\b/,                                      { $exitBuilder => 1 } ],
    [ 'TemptationFnParamsVec',                               qr/\bTemptationFnParamsVec\b/,                                  {} ],
    [ 'num2cell(ReturnFnParamsCell',                         qr/num2cell\(ReturnFnParamsCell/,                               {} ],
    [ 'CreateVectorFromParams(Parameters, ReturnFnParamNames', qr/CreateVectorFromParams\(\s*Parameters\s*,\s*ReturnFnParamNames\b/, {} ],
    [ 'CreateVectorFromParams(Parameters, TemptationFnParamNames', qr/CreateVectorFromParams\(\s*Parameters\s*,\s*TemptationFnParamNames\b/, {} ],
    [ 'rprimeFnParamsVec',                                   qr/\brprimeFnParamsVec\b/,                                      {} ],
    [ 'ReturnFnParamsCell( paren-indexing (outside fastOLG builders)', qr/\bReturnFnParamsCell\(/,                           'fastOLG' ],
);
for my $c (@checks) {
    my ($label, $re, $allow) = @$c;
    my @hits;
    for my $path (@files) {
        (my $rel = $path) =~ s{^\Q$root\E/}{};
        next if $rel =~ m{^SubCodes/ParameterStructure/};
        if (ref $allow eq 'HASH') { next if $allow->{$rel}; }
        else { next if $rel =~ /\Q$allow\E/; }
        open(my $fh, '<:raw', $path) or die;
        local $/;
        my $t = <$fh>;
        close $fh;
        my $hit = 0;
        for my $line (split /\n/, $t) { next if $line =~ /^\s*%/; if ($line =~ $re) { $hit = 1; last; } }
        push @hits, $rel if $hit;
    }
    printf "  post-check %-62s %s\n", $label, (@hits ? scalar(@hits).' FILES STILL HIT' : 'zero hits');
    if (@hits) { print "      $_\n" for @hits[0 .. ($#hits < 9 ? $#hits : 9)]; $bad++; }
}
print(($bad ? "SWEEP CHECKS FAILED\n" : "SWEEP CHECKS PASSED\n"));
exit($bad ? 1 : 0);
