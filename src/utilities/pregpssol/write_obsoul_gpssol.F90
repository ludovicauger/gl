SUBROUTINE WRITE_OBSOUL_GPSSOL(fic_obsoul_gpssol_out, &
    kmodel,nmax,nmaxs,ns,dat0,tim0,statids,date,tslot_cent, &
    lats,lons,alts,dts,obsvalue,bias,obserrs,nobs,mask, &
    flag_blacklist, flag_writerefdata,lstatic_bias)
  USE parkind1, ONLY:JPRB,JPIM
  implicit none
  
  ! I/O variables
  character(len=100), intent(in)   :: fic_obsoul_gpssol_out
  integer(KIND=JPIM), intent(in)   :: kmodel,nmax,nmaxs,ns,dat0,tim0
  character(len=8),  dimension(nmaxs),intent(in) :: statids
  integer(KIND=JPIM),dimension(nmax), intent(in) :: date
  integer(KIND=JPIM),dimension(7),    intent(in) :: tslot_cent
  real(KIND=JPRB),   dimension(nmax), intent(in) :: obsvalue
  real(KIND=JPRB),   dimension(nmaxs),intent(in) :: lats,lons,alts,dts, &
                                                    bias,obserrs
  integer(KIND=JPIM), dimension(nmaxs,7), intent(in) :: nobs
  integer(KIND=JPIM), dimension(nmaxs,7,12), intent(in) :: mask
  logical,                            intent(in) :: flag_blacklist,flag_writerefdata,&
                                                    lstatic_bias

  ! local variables
  integer(KIND=JPIM) :: i,j,k,l,iostatus,nrecords,date_0,factor_maxpossible
  real(KIND=JPRB)    :: obsv
  character(len=150) :: string100
  character(len=8)   :: statid1

  print *,'write_obsoul_gpssol: Opening file for writing ', &
    trim(fic_obsoul_gpssol_out)
  IF (flag_blacklist) THEN
    print *,'write_obsoul_gpssol: output OBSOUL to use jointly with blacklisted data'
  ELSE
    print *,'write_obsoul_gpssol: output regular OBSOUL. For direct use'
  ENDIF

  IF (kmodel == 2) THEN ! 3-hour AROME
     factor_maxpossible=1
  ELSE IF (kmodel == 1) THEN ! 6-hour ALADIN
     factor_maxpossible=1
  ELSE ! 6-hour ARPEGE
     factor_maxpossible=7
  ENDIF

  nrecords=0
  OPEN(unit=55,file=fic_obsoul_gpssol_out,action='WRITE',iostat=iostatus)
  IF (iostatus == 0) THEN
    WRITE(unit=55,fmt="(1X,I8,1X,I2)",ERR=901) dat0,tim0
    stationloop: DO i=1,ns
      timeloop: DO j=1,7
!        IF ( (dts(i) >  5. .and. nobs(i,j) >  0) .or. &
!           & (dts(i) == 5. .and. nobs(i,j) >  2) ) THEN
        IF ( nobs(i,j) >  0) THEN
          obsv=0.
          obsloop: DO k=1,nobs(i,j)
            obsv=obsv+obsvalue(mask(i,j,k))
          ENDDO obsloop
          obsv=obsv/FLOAT(nobs(i,j))
!    Select if you want Static Bias  Correction
          IF ( lstatic_bias ) obsv=obsv-bias(i)
          l=mask(i,j,1)
          IF (tslot_cent(j) == 0) THEN
            date_0=dat0
          ELSE
            date_0=date(l)
          ENDIF
          statid1=statids(i)
          !IF (flag_blacklist) statid1(5:5)='X'
          WRITE(string100,fmt="(A10,1X,F10.5,2X,F10.5,2X,A1,A8,A1,&
          &2X,I8,1X,I6,1X,F6.1,1X,A13,1X,F5.1,1X,G11.5,1X,F7.5,1X,I10)",&
!          A10)", &
          ERR=902) &
          '17 1  110 ',lats(i),lons(i),'''',statid1,'''',date_0, &
          tslot_cent(j),alts(i),'1 11111 0 128', &
          dts(i)*float(nobs(i,j)),obserrs(i),obsv, INT(bias(i)*1.e6,JPIM)
          !,'2147483647'
          WRITE(unit=55,fmt=*,ERR=901) trim(string100)
          nrecords=nrecords+1
        ENDIF
        cycle timeloop
   902  print *,'write_obsoul_gpssol: WARNING: could not write record with', &
        '17 1 3110 ',lats(i),lons(i),'''',statid1,'''',date_0, &
          tslot_cent(j),alts(i),'1 11111 0 128', &
          dts(i)*float(nobs(i,j)),obserrs(i),obsv,'2147483647'
      ENDDO timeloop
    ENDDO stationloop
  ELSE
    print *,'write_obsoul_gpssol: Could not open file ', &
      trim(fic_obsoul_gpssol_out),' for writing.'
  ENDIF
  CLOSE(unit=55)
  print '(A,I5,A)','write_obsoul_gpssol: Finished writing output file. Wrote a total of ', &
    nrecords,' records.'
  print '(A,I5,A,I3,A)','write_obsoul_gpssol: Maximum nb of obs given &
    &list_gpssol and model  ', &
    factor_maxpossible*ns, &
    ' records. Ratio ',INT(REAL(nrecords)/REAL(factor_maxpossible*ns)*100.),'%'

  IF (flag_writerefdata) THEN
    print *,'write_obsoul_gpssol: Opening REFDATA.gpssol for writing'
    OPEN(unit=55,file='REFDATA.gpssol',action='WRITE',iostat=iostatus)
    IF (iostatus == 0) THEN
      WRITE(unit=55,fmt="(A8,1X,A8,1X,A16,1X,I8,1X,I2,1X,I8,1X,I9,1X,I1,1X,I4)",ERR=906) &
         'gpssol  ','OBSOUL  ','gpssol          ',dat0,tim0,nrecords,nrecords,5,0
    ELSE
      print *,'write_obsoul_gpssol: Could not open file REFDATA.gpssol for writing'
    ENDIF
    CLOSE(unit=55)
    print *,'write_obsoul_gpssol: Finished writing REFDATA.gpssol'
  ENDIF

  return

 901 print *,'write_obsoul_gpssol: ERROR: could not write to file ', &
     trim(fic_obsoul_gpssol_out)
  CLOSE(unit=55)
  return

 906 print *,'write_obsoul_gpssol: ERROR: could not write to file REFDATA.gpssol'
  CLOSE(unit=55)
  return

END SUBROUTINE WRITE_OBSOUL_GPSSOL
