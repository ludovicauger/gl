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
  integer(KIND=JPIM) :: iostatus,ls,begstatid,endstatid,endhdr, &
                        i0,i1,istuff3(3),n_totalrecords,dat1,tim1, &
                        ZNCIRLN,ZNCIOTP,ZNNCIOCH,ZNCINLV,ZNCIRFL,ZNCISTD, &
                        ZOBSTYPE
  character(len=150) :: string150
  character(len=8)   :: statid1
  real(KIND=JPRB)    :: obserr0,lat1,lon1,alt1,dt1,obsvalue1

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
      string150(:)=' '
      READ(unit=55,fmt="(A150)",iostat=iostatus, ERR=905) string150
      IF (iostatus /= 0) EXIT
      n_totalrecords=n_totalrecords+1
      ls=len_trim(string150)
      !print *,'string150 ','BEG'//string150(1:ls)//'END'
      READ (string150,fmt=*,ERR=905) istuff3
      IF (istuff3(1) .ne. 17 .or. &
        & istuff3(2) .ne. 1 .or. &
        & MOD(istuff3(3),1000000) .ne. 3110) cycle readloop
      READ (string150,fmt=*,ERR=905) &
        ZNCIRLN,ZNCIOTP,ZNNCIOCH, &
        lat1,lon1,statid1,       &
        dat1,tim1,alt1, &
        ZNCINLV,ZNCIRFL,ZNCISTD, &
        ZOBSTYPE, dt1, obserr0, obsvalue1
      IF (ZNCINLV .ne. 1 .or. ZNCIRFL .ne. 11111 .or. &
        & ZNCISTD .ne. 0 .or. ZOBSTYPE .ne. 128) cycle readloop
      IF (n >= nmax) THEN
         print *,'read_obsoul_gpssol: WARNING: nmax should be increased:',nmax
         cycle readloop
      ENDIF
      n=n+1
      statid(n)=statid1
      lat(n)=lat1
      lon(n)=lon1
      date(n)=dat1
      hhmmss(n)=tim1
      alt(n)=alt1
      dt(n)=dt1
      obsvalue(n)=obsvalue1
      !print *,'statid/date/hhmmss/lat/lon/alt/dt/obsvalue'
      !print *,statid(n),date(n),hhmmss(n),lat(n),lon(n),alt(n),dt(n),obsvalue(n)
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
