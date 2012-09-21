%axis =(

 # Range on the Y axis for different variables
  
 # gp or sp variables
 #PRE_PREHYD =>   { ymin => 1.e-7, ymax => 5.e-6, },
 #PREHYDS =>      { ymin => 0.,    ymax => 5.e3,  },
 #SRC =>          { ymin => 1.e-6, ymax => 1.e-5, },
 #TEMP =>         { ymin => 250.,  ymax => 270.,  },
 #TKE =>          { ymin => 0.,    ymax => 5.e-1, },
 #D4 =>           { ymin => 5.e-6, ymax => 1.e-5, },
 #DIV =>          { ymin => 1.e-6, ymax => 5.e-5, },
 #VOR =>          { ymin => 1.e-6, ymax => 5.e-5, },
 #CLOUD_FRACTI => { ymin => 0.,    ymax => 0.5,   },
 #KE =>           { ymin => 0.,    ymax => 5.e2,  },
 #GRAUPEL =>      { ymin => 1.e-9, ymax => 2.e-5, },
 #RAIN =>         { ymin => 1.e-9, ymax => 2.e-5, },
 #SNOW =>         { ymin => 1.e-9, ymax => 2.e-5, },
 #SOLID_WATER =>  { ymin => 1.e-9, ymax => 2.e-5, },
 #LIQUID_WATER => { ymin => 1.e-9, ymax => 5.e-5, },
 #HUMI_SPECIFI => { ymin => 1.e-3, ymax => 5.e-3, },

 CPU => { lw => 1, },
 JO  => { xlabel => "Iterations", xscale => 1,},
 JB  => { xlabel => "Iterations", xscale => 1,},
 JC  => { xlabel => "Iterations", xscale => 1,},
 JT  => { xlabel => "Iterations", xscale => 1,},

);

sub plot_norm {
 #
 # Create gnuplot file and png plots
 #

 $infile = shift @_ ;
 $dtg    = shift @_ ;

 print "INFILE $infile \n";

 open INFILE, "<$infile" or print "WARNING:Could not find $infile \n";

 @labels = split(' ',<INFILE>);
 shift @labels ;

 $j = 1 ;
 foreach $label (@labels) {

   $j++ ;

   $fileout = "${label}_$dtg";
  
   open GP, ">$fileout.gp";

   # Type dependend settings
   if ( exists($axis{$label}{ymin}) ) {
      $yrange="set yrange[$axis{$label}{ymin}:$axis{$label}{ymax}]" 
   } else {
     $yrange="";
   } ;

   if ( exists($axis{$label}{xlabel}) ) {
      $xlabel="$axis{$label}{xlabel}" 
   } else {
     $xlabel="Hours from $dtg" ;
   } ;

   $xscale=$axis{$label}{xscale} or $xscale = 3600;
   $lw=$axis{$label}{lw} or $lw=8;

   print GP <<EOF;
    set terminal png
    set output '$fileout.png'
    set title "$label"
    set xlabel"$xlabel" ;
    $yrange
    set grid
    plot \\
EOF

   $add="";
   for ( $n=0 ; $n <= $nsearch ; $n++ ) {
     if ( $nsearch > 0 ) {
      $i = -$fcint * $n ;
      $sdtg =`mandtg $dtg + $i`; chop $sdtg;
      $tshift = $fcint * $n * 3600 ;
      $file="${type}_$sdtg.dat" ;
     } else {
      $file=$infile ;
      $sdtg = $dtg ;
      $tshift = 0 ;
     } ;

     $add ="," if $n > 0 ;
     if ( -s $file) { $add ="," if $n > 0 ; print GP "$add '$file' using (\$1-$tshift)/$xscale:$j title  '$sdtg' with lines lt $n+1 lw $lw"; }

   };

   print "Plot $fileout.png\n";
   system("gnuplot $fileout.gp") ;

 } ;

} ;

sub print_norm () {

  $filename = shift @_ ;
  $norm     = shift @_ ;

  print "$filename $norm\n";

  my $writeme = 1;
  @times = ();


  for $time ( keys %{$norm} ) {
       @times = (@times,$time);
  }

  @times = sort { $a <=> $b } @times;

  open OUTFILE,"> $filename ";
  print "Writing to $filename\n";

  for $key ( @times ) {

    if ( $writeme ) {

      # Write the header 
      # Remove . from labels, causes problem when plotting

      @A = ();
      for $role ( sort keys %{ ${$norm}{$key} } ) {
        @A = (@A,$role) ;
      } ;
      $txt = join(' ',@A);
      $txt =~ s/\./_/g;
      print OUTFILE "# $txt\n";
      $writeme = 0 ;
    } ;

    @B = ($key) ;
     for $role ( @A ) {
      @B = (@B,${$norm}{$key}{$role}) ;
    } ;

    $txt = join(' ',@B);
    print OUTFILE "$txt\n";

  };

  close OUTFILE ;

} ;

1; 
