#!/usr/bin/perl

use strict;
use warnings;
use Fortran90_stuff qw( slurpfile slurp_fpp slurp_split
                        slurp2array array2slurp slurp2file
                        setup_parse expcont study $study_called cont_lines
                        writefile readfile );
use Data::Dumper;
use File::Basename;

$Data::Dumper::Indent = 1;
use IO::Handle;
open (STDERR, '>&', STDOUT);
STDOUT->autoflush(1);
STDERR->autoflush(1);

my $cpp_def='';
my $cpp_undef='';
#RJ: FPP some stuff, for testing
#RJ:  defines to activate
#    $cpp_def ='LINUX|LITTLE|LITTLE_ENDIAN|HIGHRES|ADDRESS64|BLAS|STATIC_LINKING';
#    $cpp_def.='|SFX_NETCDF|FA|LFI|ARO|OL|ASC|TXT|BIN';
#    $cpp_def.='|SFX_FA|SFX_LFI|SFX_ARO|SFX_OL|SFX_ASC|SFX_TXT|SFX_BIN';
#    $cpp_def.='|ALADIN|NOMPI|SFX_NOMPI';

#RJ:  defines to deactivate
#    $cpp_undef= 'AIX64|RS6K|IBM_HPM|NECSX|VPP|BOM|FUJITSU|CRAY|T3D|SV2|SGI|DEC|HPPA|DEC';
#    $cpp_undef.='|__PGI|__INTEL_COMPILER|SUN4|DEBUG|DYNAMIC_LINKING|SERIAL|REALHUGE';
#    $cpp_undef.='|_BUFR_[A-Z]++|IRISHBUFR|HIRLAM|SERIAL|NAG';
#    $cpp_undef.='|HAS_MAGICS|NEW_MAGICS|NOT_REALLY_USED_HERE|OBSOLETE|ODB_API_SUPPORT';
#    $cpp_undef.='|RTTOV_[A-Z0-9_]++|_RTTOV_[A-Z_]++';
#    $cpp_undef.='|USE_MATMUL|USE_8_BYTE_WORDS|USE_CTRIM';
#    $cpp_undef.='|USE_SAMIO|WITH_NEMO|WITH_OASIS|MPI1|SQL';
#    $cpp_undef.='|USE_NETCDF|FLUX|PATHSCALE|PALADIN|ESATSFUN';
#    $cpp_undef.='|MNH|SFX_MNH';
#    $cpp_undef.='|OLD_SSMI_IMPLEMENTATION|NOTYETFIXED|FIXME';

#RJ: fpp only needed to fully parse all cy40 harmonie F90 sources without modifications,
#RJ  NEW_MAGICS define in src/odb/lib/Magics_dummy.F90, should be removed there
    $cpp_def.='SCALAR|in_surfex';
    $cpp_undef='NEW_MAGICS|ODB_API_SUPPORT|RS6K|NECSX|REALHUGE';

{
  my (@files);
  (@files) = @ARGV;
  &setup_parse();
  my $locintfbldir=$ENV{LOC_INTFBDIR} or die "LOC_INTFBDIR not defined ";
  my $intfbldir=$ENV{INTFBDIR} or die "INTFBDIR not defined ";

  our ${f90s_FORGIVE_ME}=1;

  our $study_called;

  for my $fname (@files) {
    next unless ($fname=~/\.(?:F90|F95|F03|F08|f90|f95|f03|f08)$/);
    unless ( -f $fname){
        warn "Warning: file $fname does not exists";
        next;
    }
    print "Working on file $fname \n";
    my $slurp;
    &slurpfile(\$fname,\$slurp);

    &slurp_fpp(\$slurp,\$cpp_def,\$cpp_undef);

#RJ: if current file has something like ^MODULE MODI_... don't bother, mainly surfex->av_pgd
    if($slurp=~/(?:^|[\n])[ ]*+MODULE[ \n]++MODI_([\w]++)/i) {
      warn "Warning[mkintfbl]: module modi_$1 detected in ".$fname.", skipping\n";
      next;
    }

    my @splitted_units;
    &slurp_split(\$slurp,\$fname,\@splitted_units);

    foreach my $ii (0..$#splitted_units) {
      my $cur_fname=$fname;
      if($ii>0) {
        $cur_fname=~s/(\.[fF][0-9][0-9])$/__SPLIT$ii$1/;
      }
      my (%prog_info);
      my @statements=();
      my @lines;
      &slurp2array(\$splitted_units[$ii],\@lines);

      &expcont(\@lines,\@statements);
      $study_called=0;
#RJ:some safety
      {
        local $@;
        eval{&study(\@statements,\%prog_info);};
        if($@) {
          warn "Warning[mkintfbl]: study crashed- ".$cur_fname."\n";
          next;
        }
      }
      print Dumper(\%prog_info);

      my (@interface_block,@line_hash,$ftemp);
      $ftemp=$fname;
      $ftemp=~s/^.*[\/]//;
#RJ:some safety
      {
        local $@;
        eval{&hm_create_interface_module (\@statements,\@interface_block,\$ftemp);};
        if($@) {
          warn "Warning[mkintfbl]: create_intfb crashed- ".$cur_fname."\n";
          next;
        }
      }
      unless(@interface_block) {
        next;
      }
      &cont_lines (\@interface_block,\@lines,\@line_hash);

      my $int_block_fname = lc($ftemp);
      unless ($int_block_fname =~ /^[\w]/) {
        warn "Warning[mkintfbl]: get unit name failed - ".$int_block_fname."\n";
        next;
      }
      $int_block_fname="modi_".$int_block_fname.".F90";
#NS      $int_block_fname="modi_".$int_block_fname if ($int_block_fname eq basename($fname)); 	 
      my $ofname = "$intfbldir/$int_block_fname";
      my $remake = 1;
      my $slurpout="";
      &array2slurp(\@lines,\$slurpout);
      if (-f $ofname) {
            my $slurpold="";
            &slurpfile(\$ofname,\$slurpold);
            $remake=0 if ($slurpold eq $slurpout);
      }
      if ($remake) {
          print "WRITE INTERFACE BLOCK $int_block_fname \n";
            $int_block_fname = "$locintfbldir/$int_block_fname";
            print "$int_block_fname \n";
            &slurp2file(\$int_block_fname,\$slurpout);
      }
      else {
        print "INTERFACE BLOCK $int_block_fname UNCHANGED \n"
      }
    }
  }
}


sub hm_create_interface_module {

use Fortran90_stuff qw( create_intfb $f90s_ALLOW_DIRTY_MOD_REGEX
                        $f90s_INTFB_GENERIC $f90s_INTFB_INC_IMPNONE
                        $f90s_PREFER_DOUBLE_CONT );

# Create a "minimal" interface block for subroutines
  my($statements,$interface_blocks,$foldname) = @_;
  our(${f90s_PREFER_DOUBLE_CONT});
  our(${f90s_ALLOW_DIRTY_MOD_REGEX});
  our(${f90s_INTFB_GENERIC});
  our(${f90s_INTFB_INC_IMPNONE});
  @$interface_blocks=();

  my($href);
  my $parse=0;
  my @intz=();
  my @intfb=();
  my $cur_fname='';

  ${f90s_PREFER_DOUBLE_CONT}=0;

#RJ: choose interface simple vs generic
  ${f90s_INTFB_GENERIC}=0;
  ${f90s_INTFB_INC_IMPNONE}=1;

#RJ: attempt to clean up interface dependencies, most can be avoided by code fixes,except third one
#RJ: if left empty - includes all without only
  if(${f90s_ALLOW_DIRTY_MOD_REGEX} eq '') {
    ${f90s_ALLOW_DIRTY_MOD_REGEX}= 'PARKIND1|LFI_PRECISION|YOMCMA';  #common
    ${f90s_ALLOW_DIRTY_MOD_REGEX}.='|SPECTRAL_COLUMNS_MIX|GRIDPOINT_FIELDS_MIX|SPECTRAL_FIELDS_MOD';
    ${f90s_ALLOW_DIRTY_MOD_REGEX}.='|CONTROL_VECTORS|RANDOM_NUMBERS_MIX|JB_CONTROL_VECTORS_MOD'; #as usual
    ${f90s_ALLOW_DIRTY_MOD_REGEX}.='|MODD_BUDGET|MODD_CH_INIT_JVALUES'; #from mpa
    ${f90s_ALLOW_DIRTY_MOD_REGEX}.='|MODD_FMDECLAR|MODD_TYPE_DATE_SURF|MODD_TYPE_SNOW|MODD_TYPE_EFUTIL|MODD_TYPES_GLT'; #from surfex
    ${f90s_ALLOW_DIRTY_MOD_REGEX}.='|YOMCMEMTYPES|YOAMSU|MOD_KFGRID'; #from sat
    ${f90s_ALLOW_DIRTY_MOD_REGEX}.='|ODB_MODULE|ISO_C_BINDING|EXTR_MODULE_1C|RAD_BIAS_1C_UTI'; #from odb
  }

# Gather information needed to create interface block for routine
  foreach $href (@$statements) {
    next if($href->{content} eq 'comment');
    next if($href->{exec});
    next if($href->{in_contain});
    next if($href->{content} eq 'in_interface');

#RJ: ignore program and module, but if commented out, should extract externally visible ones if present
    if(($href->{content} eq 'PROGRAM') || ($href->{content} eq 'MODULE')) {
      warn "Warning[INTFB]: skipping ".$href->{statement};
      @$interface_blocks=();
      return;
    }
    if(($href->{content} eq 'SUBROUTINE') || ($href->{content} eq 'FUNCTION')) {
      if($parse != 0) {
        warn "Warning[INTFB]: unexpected ".$href->{statement};
        @$interface_blocks=();
        return;
      }
      if($href->{content} eq 'SUBROUTINE') {
        $parse=1;
      }
      elsif($href->{content} eq 'FUNCTION') {
        $parse=2;
      }
    }
    if($parse != 0) {
#RJ: remove existing pre/post inserts if any
      delete $href->{pre_insert} if(exists $href->{pre_insert});
      delete $href->{post_insert} if(exists $href->{post_insert});
      push(@intz,$href);
      if((($href->{content} eq 'ENDSUBROUTINE') && ($parse == 1)) || (($href->{content} eq 'ENDFUNCTION') && ($parse == 2))) {
        $parse=0;
        &create_intfb(\@intz,\@intfb,\$cur_fname);
        
#RJ: zero out for safety
        @intz=();

#RJ: modi interface overrides
        {
        my $myhref;
        for $myhref (@intfb) {
          if(($myhref->{content} eq 'SUBROUTINE') || ($myhref->{content} eq 'FUNCTION')) {
            my $fname2=$$foldname;
            $fname2=~s/\.f90/.D/;
#RJ: for reproducibility
#            $myhref->{pre_insert} = "!depfile:".$fname2."\nMODULE MODI_".uc($cur_fname)."\n".$myhref->{pre_insert};
            $myhref->{pre_insert} = "!depfile:".$fname2."\nMODULE MODI_"."$cur_fname"."\n".$myhref->{pre_insert};
          }
          if(($myhref->{content} eq 'ENDSUBROUTINE') || ($myhref->{content} eq 'ENDFUNCTION')) {
            $myhref->{post_insert}.="END MODULE MODI_"."$cur_fname"."\n";
          }
        }
        }
#RJ: output interface
        push(@$interface_blocks,@intfb);
#RJ: consider only first interface block, comment out to include rest if present
        last;
      }
    }
  }
  if($parse != 0) {
    warn "Warning[INTFB]: failed to find end unit ".$cur_fname."\n";
    @$interface_blocks=();
    return;
  }
  $$foldname=$cur_fname;
}
