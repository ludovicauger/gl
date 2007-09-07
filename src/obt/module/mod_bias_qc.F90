  MODULE mod_bias_qc

!-------------------------------------------------------------------------
!  Module containing data quality check and other subroutines for the 
!  bias correction calculations
!
!  Author: Christina K"opken, stc
!  Version:
!  20010911  stc : Initial version
!  20020422  stc : Add GOES quality check subrotine, add MET-5 solar stray
!                  Update MET-7 solar stray light
!-------------------------------------------------------------------------

  CONTAINS

!------------------------------------------------------------------------------------
  SUBROUTINE METEO_QC(zangle,zoro,n_info,csr_info_wv,csr_info_ir,l_qc)
!------------------------------------------------------------------------------------
! Subroutine to perform QC for METEOSAT data.
! Method : - Reject data with high viewing angle or orography (as in IFS blacklist)
!          - QC for WV channel : reject data with %clear < 70.
!          - %clear = percentage of clear spots within quadrant (i.e. percentage of
!            spots used to calculate CSR of the quadrant)
!
! Author : C. Koepken, Aug 2001
!------------------------------------------------------------------------------------
  IMPLICIT NONE

  INTEGER, INTENT(IN)   ::    &
    n_info
  LOGICAL, INTENT(OUT)  ::    &
    l_qc
  REAL, INTENT(IN)      ::    &
    zangle,zoro         ,& ! satellite zenith angle, height of orography
    csr_info_wv(n_info) ,& !%clear, %cloud, stdv of WV CSR
    csr_info_ir(n_info)    !%clear, %cloud, stdv of IR CSR

!------------------------------------------------------------------------------------

  IF (n_info < 1 ) STOP 'Too few pieces of info to do QC for METEOSAT'

  l_qc = .true.

  IF (zoro       > 1500.  ) l_qc = .false.
  IF (zangle     > 60.    ) l_qc = .false.
  IF (csr_info_wv(1) < 70.) l_qc = .false.

  RETURN

!------------------------------------------------------------------------------------
  END SUBROUTINE METEO_QC

  SUBROUTINE GOES_QC(isat,ihour,imin, &
                     zangle,zoro,n_info,csr_info_wv,l_sea,nchan,fgdep_win,l_qc)
!------------------------------------------------------------------------------------
! Subroutine to perform QC for GOES imager CSR data (trying to minimise cloud
! contamination in the CSR data). Same criteria used as in IFS blacklisting.
! Method : - Reject data with high viewing angle or orography (as in IFS blacklist)
!          - QC for WV channel : reject data with %clear < 40. over land
!                                                 IR11.9-dep < -3. over sea
!          - reject hours 4-7 UTC for GOES-08 (midnight calibration problem)
!          - %clear = percentage of clear spots within quadrant (i.e. percentage of
!            spots used to calculate CSR of the quadrant)
!
! Author : C. Koepken, Apr 2002
!------------------------------------------------------------------------------------
  IMPLICIT NONE

  INTEGER, INTENT(IN)   ::    &
    n_info,nchan,isat,ihour,imin
  LOGICAL, INTENT(IN)  ::    &
    l_sea
  LOGICAL, INTENT(OUT)  ::    &
    l_qc
  REAL, INTENT(IN)      ::    &
    zangle,zoro         ,& ! satellite zenith angle, height of orography
    csr_info_wv(n_info) ,& !%clear, %cloud, stdv of WV CSR
    fgdep_win(nchan)       ! departures OBS-FG

  INTEGER   :: itime

!------------------------------------------------------------------------------------

  IF (n_info < 1 ) STOP 'Too few pieces of info to do QC for GOES'
  IF (nchan < 3 ) STOP 'Need channel 3 for GOES QC'

  l_qc = .true.
  itime=ihour*100 + imin

  IF (isat == 252) THEN
     IF (itime >= 0330 .and. itime < 0730 ) l_qc = .false.
  ELSEIF (isat == 253) THEN
     IF (itime >= 1830 .or. itime < 0130 ) l_qc = .false.
  ELSEIF (isat == 254) THEN
     IF (itime >= 0800 .and. itime < 1000 ) l_qc = .false.
  ELSEIF (isat == 256) THEN
     IF (itime >= 0330 .and. itime < 0730 ) l_qc = .false.
  ENDIF

  IF (zoro       > 1500.  ) l_qc = .false.
  IF (zangle     > 60.    ) l_qc = .false.
  IF (csr_info_wv(1) < 40.) l_qc = .false.

  IF (l_sea) THEN
     IF (fgdep_win(3) < -3.) l_qc = .false.
  ENDIF

  RETURN

!------------------------------------------------------------------------------------
  END SUBROUTINE GOES_QC

!------------------------------------------------------------------------------------
  SUBROUTINE METEO_QC_STRAY(satid,month,day,hour,l_qc)
!------------------------------------------------------------------------------------
! Subroutine to reject slots where stray light problems may be present 
! for METEOSAT data: same times/dates and used in blacklisting
! Method : - Reject data for certain slots which are possibly stray light affected
!            (should be the same as in IFS)
!            based on month and day - as determined from offline monitoring
!
! Author : C. Koepken, Aug 2001
!------------------------------------------------------------------------------------
  IMPLICIT NONE

  INTEGER, INTENT(IN)   ::    &
    satid,month,day,hour
  LOGICAL, INTENT(OUT)  ::    &
    l_qc

  INTEGER :: date

!------------------------------------------------------------------------------------

  l_qc = .true.

  date=month*100+day

! dates for METEOSAT-7
  IF (satid == 54) THEN
     IF (hour == 23) THEN
        IF (date >= 0308 .and. date <= 0413) l_qc = .false.
        IF (date >= 0827 .and. date <= 1020) l_qc = .false.
     ELSEIF (hour == 0) THEN
        IF (date >= 0215 .and. date <= 0521) l_qc = .false.
        IF (date >= 0724 .and. date <= 1222) l_qc = .false.
     ELSEIF (hour == 1) THEN
        l_qc = .false.
     ELSEIF (hour == 2 ) THEN
        IF (date >= 0120 .and. date <= 0521) l_qc = .false.
        IF (date >= 0726 .and. date <= 1130) l_qc = .false.
     ELSEIF (hour == 3 ) THEN
        IF (date >= 0126 .and. date <= 0420) l_qc = .false.
        IF (date >= 0827 .and. date <= 1028) l_qc = .false.
     ENDIF
  ELSEIF (satid == 52) THEN
     IF (hour == 20) THEN
        IF (date >= 0120 .and. date <= 0512) l_qc = .false.
        IF (date >= 0710 .and. date <= 1110) l_qc = .false.
     ELSEIF (hour == 21) THEN
        l_qc = .false.
     ELSEIF (hour == 22) THEN
        IF (date >= 0120 .and. date <= 0521) l_qc = .false.
        IF (date >= 0810 .and. date <= 1020) l_qc = .false.
     ENDIF
  ENDIF

  RETURN

!------------------------------------------------------------------------------------
  END SUBROUTINE METEO_QC_STRAY

END MODULE mod_bias_qc
