program read_obstatlog
! Extract obstat txt-files from ops log files.

character(len=255) cltext
logical llinloop

llinloop=.false.

do 

  read(7,'(A)',END=999) cltext
  if (cltext(1:20) .eq. 'BEGIN OBS STATISTICS') then
    llinloop=.true.
    read(7,'(A)',END=999) cltext
  endif
  if (cltext(1:18).eq. 'END OBS STATISTICS' .or. &
      cltext(17:36) .eq. 'END OBS STATISTICS') then
    llinloop=.false.
  endif
  if (llinloop) then
    if (cltext(12:19) .ne. 'cat stat') &
     & print '(A)', trim(cltext)
  endif

enddo

999 continue

end program read_obstatlog
