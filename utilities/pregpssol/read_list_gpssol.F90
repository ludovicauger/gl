SUBROUTINE READ_LIST_GPSSOL(fic_list_gpssol,nmaxs, &
    ns,statids,lats,lons,alts,dts,bias,obserrs)
  USE parkind1, ONLY:JPRB,JPIM
  implicit none

  ! I/O variables
  character(len=100), intent(in)   :: fic_list_gpssol
  integer(KIND=JPIM), intent(in)   :: nmaxs
  integer(KIND=JPIM), intent(out)  :: ns
  character(len=8), dimension(nmaxs), intent(out):: statids
  real(KIND=JPRB),  dimension(nmaxs), intent(out):: lats,lons,alts,dts, &
                                                    bias,obserrs

  ! local variables
  integer(KIND=JPIM) :: iostatus
  character(len=100) :: string100
  character(len=91)  :: string90
  real(KIND=JPRB)    :: lats1,lons1,alts1,dts1,bias1,junk1,obserrs1
  character(len=8)   :: statids1

  print *,'read_list_gpssol: Opening file ',trim(fic_list_gpssol)
  ns=0
  OPEN(unit=55,file=trim(fic_list_gpssol),status='OLD',action='READ', &
       iostat=iostatus)
  IF (iostatus == 0) THEN
    readloop: DO WHILE (iostatus .ne. -1)
      statids1(:)=' '
      READ(unit=55,fmt=*,ERR=900,iostat=iostatus) statids1, lats1,lons1,alts1,dts1,bias1, &
                       junk1,obserrs1
      ns=ns+1
      lats(ns)=lats1
      lons(ns)=lons1
      alts(ns)=alts1
      dts(ns)=dts1
      IF (bias1 .lt. -1.e6 .or. bias1 .gt. 1.e6) bias1=0.
      bias(ns)=bias1
      obserrs(ns)=obserrs1
      statids(ns)=statids1
      IF (len_trim(statids1) .ne. 8) ns=ns-1
      string90=string100(10:len_trim(string100))
  900 cycle readloop
    ENDDO readloop

    readif: IF (iostatus > 0) THEN
              print *,'read_list_gpssol: An error has occurred while reading.'
            ELSE
              print *,'read_list_gpssol: Finished reading. Found',ns,'records.'
            ENDIF readif
  ELSE
    print *,'read_list_gpssol: Could not open file ',trim(fic_list_gpssol)
  ENDIF
  CLOSE(unit=55)
  
END SUBROUTINE READ_LIST_GPSSOL
