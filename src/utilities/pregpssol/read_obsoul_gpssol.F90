SUBROUTINE READ_OBSOUL_GPSSOL(fic_obsoul_gpssol,nmax, &
  n,statid,date,hhmmss,lat,lon,alt,dt,obsvalue,dat0,tim0)
  USE parkind1, ONLY:JPRB,JPIM
  implicit none

  ! I/O variables
  character(len=100), intent(in)   :: fic_obsoul_gpssol
  integer(KIND=JPIM), intent(in)   :: nmax
  integer(KIND=JPIM), intent(out)  :: n,dat0,tim0
  character(len=8), dimension(nmax), intent(out) :: statid
  integer(KIND=JPIM),dimension(nmax),intent(out) :: date,hhmmss
  real(KIND=JPRB),  dimension(nmax), intent(out) :: lat,lon,alt,dt, &
                                                    obsvalue

  ! local variables
  integer(KIND=JPIM) :: iostatus, &
                      & stu1,stu2,stu3,stu4,stu5,stu6,stu7,stu8,dat1,tim1
  character(len=8)   :: statid1
  real(KIND=JPRB)    :: obserr1,lat1,lon1,alt1,dt1,obsvalue1

  print *,'read_obsoul_gpssol: Opening file ',trim(fic_obsoul_gpssol)
  n=0
  OPEN(unit=55,file=trim(fic_obsoul_gpssol),status='OLD',action='READ', &
       iostat=iostatus)

  IF (iostatus == 0) THEN
    READ(unit=55,fmt=*,iostat=iostatus) dat0,tim0
    IF (iostatus == 0) THEN
      print *,'read_obsoul_gpssol: date',dat0,'time',tim0
    ELSE
      GOTO 100
    ENDIF

    readloop: DO WHILE (iostatus == 0)

      READ(unit=55,fmt=*,iostat=iostatus,ERR=905)stu1,stu2,stu3,lat1,lon1,statid1
      print *,'read_obsoul_gpssol1:',statid1,iostatus
      IF (iostatus /= 0) EXIT

      READ(unit=55,fmt=*,iostat=iostatus,ERR=905)dat1,tim1,alt1,stu4,stu5,stu6
      IF (iostatus /= 0) EXIT

      READ(unit=55,fmt=*,iostat=iostatus,ERR=905)stu7,dt1,obserr1,obsvalue1,stu8
      print *,'read_obsoul_gpssol2:',iostatus
      IF (iostatus /= 0) EXIT

      n=n+1
      statid(n)=statid1
      lat(n)=lat1
      lon(n)=lon1
      date(n)=dat1
      hhmmss(n)=tim1
      alt(n)=alt1
      dt(n)=dt1
      obsvalue(n)=obsvalue1

       print *,'statid/date/hhmmss/lat/lon/alt/dt/obsvalue,iostat '
       print*,statid(n),date(n),hhmmss(n),lat(n),lon(n),alt(n),obsvalue(n),iostatus

 905  cycle readloop
    ENDDO readloop

100 readif: IF (iostatus > 0) THEN
              print *,'read_obsoul_gpssol: An error has occurred while reading.'
            ELSE
              print *,'read_obsoul_gpssol: Finished reading. Found',n,' gpssol records.'
            ENDIF readif
  ELSE
    print *,'read_obsoul_gpssol: Could not open file ',trim(fic_obsoul_gpssol)
  ENDIF
  CLOSE(unit=55)

END SUBROUTINE READ_OBSOUL_GPSSOL
