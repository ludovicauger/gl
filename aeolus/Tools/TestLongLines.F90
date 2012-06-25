program testpr
  !  #[ Documentation:
  !     a simple test program to write some very long strings in a few
  !     different ways to stdout, in order to test the unwanted "feature" 
  !     that some fortran compilers break the line at for example 
  !     column 80, or 134.
  !
  !     Written by: J. de Kloe, KNMI
  !
  !  #]
  !  #[ Modifications
  !     01-Apr-2009 J. de Kloe  increased the length of the teststrings
  !                             from 120 to 150, since the NECSX machine
  !                             apparently breaks lines at column 134....
  !  #]
  
  ! length 150 chars
  ! note that 160 chars (as I tried first) might not be such
  ! a good idea, since it is a multiple of 80 (at which some compilers
  ! break the line), so that might end up in 3 lines of output ...
  print *,"1234567890abcdefghij1234567890abcdefghij"//&
          "1234567890abcdefghij1234567890abcdefghij"//&
          "1234567890abcdefghij1234567890abcdefghij"//&
          "1234567890abcdefghij1234567890"
  print *,"1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
          "3333333333cccccccccc4444444444dddddddddd"//&
          "5555555555eeeeeeeeee6666666666ffffffffff"//&
          "7777777777gggggggggg8888888888"

  ! note that having the format print only 100 characters,
  ! so not the full string length, is on purpose here.
  print "(a100)","1234567890abcdefghij1234567890abcdefghij"//&
                 "1234567890abcdefghij1234567890abcdefghij"//&
                 "1234567890abcdefghij1234567890abcdefghij"//&
                 "1234567890abcdefghij1234567890"
  print "(a100)","1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
                 "3333333333cccccccccc4444444444dddddddddd"//&
                 "5555555555eeeeeeeeee6666666666ffffffffff"//&
                 "7777777777gggggggggg8888888888"

  write(*,*) "1234567890abcdefghij1234567890abcdefghij"//&
             "1234567890abcdefghij1234567890abcdefghij"//&
             "1234567890abcdefghij1234567890abcdefghij"//&
             "1234567890abcdefghij1234567890"
  write(*,*) "1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
             "3333333333cccccccccc4444444444dddddddddd"//&
             "5555555555eeeeeeeeee6666666666ffffffffff"//&
             "7777777777gggggggggg8888888888"

  ! note that having the format print only 100 characters,
  ! so not the full string length, is on purpose here.
  write(*,"(a100)") "1234567890abcdefghij1234567890abcdefghij"//&
                    "1234567890abcdefghij1234567890abcdefghij"//&
                    "1234567890abcdefghij1234567890abcdefghij"//&
                    "1234567890abcdefghij1234567890"
  write(*,"(a100)") "1111111111aaaaaaaaaa2222222222bbbbbbbbbb"//&
                    "3333333333cccccccccc4444444444dddddddddd"//&
                    "5555555555eeeeeeeeee6666666666ffffffffff"//&
                    "7777777777gggggggggg8888888888"

end program testpr
