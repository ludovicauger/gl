      SUBROUTINE SUEDFI


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NSTOP    ,LELAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMINI   , ONLY : NEINI    ,LBIAS    ,LINCR
      USE YOMDFI   , ONLY : HWOPF    ,HWOPFA   ,HWREC    ,NTPDFI   ,
     &            NORDFI   ,NEDFI    ,NSTDFI   ,NSTDFIA  ,TAUS     ,
     &            TAUP     ,TAUC     ,RTDFI    ,RTDFIA   ,LRECURS  ,
     &            LADIFH
      USE YOMARG   , ONLY : NARGS    ,UTSTEP

#ifdef DOC

!     PURPOSE
!     -------
!     INITIALIZE CONSTANTS FOR DFI

!     INTERFACE
!     ---------
!     *CALL* SUEDFI*

!       EXPLICIT ARGUMENTS : None
!       ------------------

!       IMPLICIT ARGUMENTS : Common YEMDFI
!       ------------------

!     REFERENCE
!     ---------
!     ARPEGE/ALADIN documentation

!     AUTHOR
!     ------
!     Gabor Radnoti GMAP/MICECO

!     MODIFICATIONS
!     -------------
!     Original: 1992.12.24
!     R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!     D. Giard     : 93-07-28 SUEFW called by SUEDFI now; option NEDFI=0
!     D. Giard     : 93-08-24 options NEDFI=7 and 8 ; recursive filters
!     D. Giard     : 93-10-26 higher order recursive filters
!     D. Giard     : 94-01-03 date in case of forward filtering
!     D. Giard     : 94-10-18 adiabatic time-step
!                             effective delay for recursive filters
!     V. Ivanovici : 95-01-19 options for incremental init. moved to SUEINI
!     D. Giard                backward-forward recursive filtering
!     D. Giard     : 96-01-18 Dolph-Chebyshev filters
!                             filter type defined by NTPDFI
!                             initialization of boundary fields suppressed
!     D. Giard     : 98-01-29 key LADIFH
!     D. Giard     : 98-08-27 Set-up through command line
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      REAL, EXTERNAL :: FSPAND

#include "namdfi.h"

!       1. SET UP DEFAULT VALUES FOR NAMDFI
!          --------------------------------

!        1.0 Check initialization type

      IF (NEINI.NE.2.AND.NEINI.NE.4) RETURN

!        1.1 Set implicit default values

      ZH= 3600.
      LRECURS = .FALSE.
      LADIFH  = .FALSE.
      NTPDFI  = 1
      NORDFI  = 2
      TAUS    =  3.*ZH
      TAUP    = 12.*ZH
      TAUC    =  6.*ZH
      NEDFI   = 0
      RTDFI   = 900.
      RTDFIA  = RTDFI
      NSTDFI  = 12
      NSTDFIA = NSTDFI

! Modifications if command line is used

      IF (NARGS.NE.0) THEN
        LADIFH = .TRUE.
        NTPDFI = 4
        NEDFI  = 7
        RTDFI  = UTSTEP
        RTDFIA = UTSTEP
        IF (LELAM) THEN
          TAUS =  3.*ZH
        ELSE
          TAUS =  5.*ZH
        ENDIF      
        ZRI = .05
        LLD = .TRUE.
        ZSP = FSPAND(TAUS,ZRI,LLD,RTDFI)
        NSTDFI = NINT(ZSP/2.)
        IF (2.*NSTDFI.LT.ZSP) NSTDFI=NSTDFI+1
      ELSE
      ENDIF      

!        1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
      ELSE
      ENDIF

!       2. READ NAMDFI
!          -----------

      CALL POSNAM(NULNAM,'NAMDFI')
      READ(NULNAM,NAMDFI)

!       3. CHECK NAMDFI
!          ------------


      IF (RTDFI.LE.0.) CALL ABOR1(' TIME-STEP FOR DFI <= 0 !')
      IF (NSTDFI.GT.90) CALL ABOR1(' TOO MANY DFI STEPS')
      IF (NEDFI.LT.0.OR.NEDFI.GT.7) NEDFI=0
      IF (NEDFI.GT.0.AND.NEDFI.LT.6.AND.LRECURS)
     &  CALL ABOR1(' PB WITH OPTION AND FILTER')
      IF ((NEDFI.GT.2.AND.NEDFI.LT.6) .AND. (LBIAS.OR.LINCR))
     &  CALL ABOR1(' INCREMENTAL DFI NOT CODED FOR NEDFI=3 4 5')

      IF (LRECURS) THEN
        IF (TAUC.LE.0.) CALL ABOR1(' CHECK CUT-OFF PERIOD !')
        IF (NTPDFI.LT.1.OR.NTPDFI.GT.3) NTPDFI=1
        IF (NORDFI.LT.1.OR.NORDFI.GT.20)
     &    CALL ABOR1(' INVALID ORDER FOR RECURSIVE FILTER')
        IF (NORDFI.NE.2.AND.NTPDFI.EQ.2)
     &    CALL ABOR1(' ORDER 2 ONLY FOR FLAT-DELAY RECURSIVE FILTER')
        IF (2*NSTDFI.LT.NORDFI)
     &    CALL ABOR1(' NUMBER OF TIME-STEPS LOWER THAN ORDER !')

      ELSE
        IF (NTPDFI.LT.1.OR.NTPDFI.GT.4) NTPDFI=1
        IF (NTPDFI.EQ.4) THEN
          IF (TAUS.LE.0.) CALL ABOR1(' CHECK STOP-BAND PERIOD !')
          TAUC= 2.*TAUS
        ELSEIF (NTPDFI.EQ.3) THEN
          IF (NSTDFI.GE.64)
     &      CALL ABOR1(' TOO MANY DFI STEPS FOR OPTIMAL FILTER')
          IF (TAUS.LE.0..OR.TAUP.LE.0..OR.TAUP.LT.TAUS)
     &      CALL ABOR1(' CHECK STOP-BAND AND PASS-BAND PERIODS !')
          TAUC= 2./((1./TAUS)+(1./TAUP))
        ELSE
          TAUC= 2.*NSTDFI*RTDFI
        ENDIF
      ENDIF

      ZSPAN= 2.*NSTDFI*RTDFI
      IF (NEDFI.EQ.1.OR.NEDFI.EQ.6) THEN
        RTDFIA= RTDFI
        NSTDFIA= NSTDFI
      ELSE
        IF (RTDFIA.LE.0.) CALL ABOR1(' ADIAB. TIME-STEP FOR DFI <= 0 !')
        RTDFIA= MIN(RTDFI,RTDFIA)
        NSTDFIA= NINT(ZSPAN/RTDFIA/2.)
        RTDFIA= ZSPAN/REAL(2*NSTDFIA)
        IF (NEDFI.EQ.4.OR.NEDFI.EQ.5.OR.NEDFI.EQ.7) THEN
          IF (NSTDFIA.GT.90) CALL ABOR1(' TOO MANY ADIAB. DFI STEPS')
          IF (NSTDFIA.GE.64 .AND. (NTPDFI.EQ.3.AND..NOT.LRECURS))
     &      CALL ABOR1(' TOO MANY ADIAB. DFI STEPS FOR OPTIMAL FILTER')
        ENDIF
      ENDIF

!       4. COMPUTE FILTERING WEIGHTS
!          -------------------------

      CALL SUEFW

!       5. PRINT
!          -----


      WRITE(NULOUT,'(/,'' ****COMMON /YEMDFI/****'',/)')
      IF (NEDFI.EQ.0)
     &  WRITE(NULOUT,'('' ONLY COMPUTING DFI WEIGHTS'')')
      IF (NEDFI.EQ.1)
     &  WRITE(NULOUT,'('' ADFI FOR INITIAL FIELDS'')')
      IF (NEDFI.EQ.2)
     &  WRITE(NULOUT,'('' NON-CORRECTED DDFI FOR INITIAL FIELDS'')')
      IF (NEDFI.EQ.3)
     &  WRITE(NULOUT,'('' DDFI FOR INITIAL FIELDS'')')
      IF (NEDFI.EQ.4)
     &  WRITE(NULOUT,'('' ADFI+DDFI FOR INITIAL FIELDS'')')
      IF (NEDFI.EQ.5)
     &  WRITE(NULOUT,'('' MODIFIED DDFI FOR INITIAL FIELDS'')')
      IF (NEDFI.EQ.6) THEN
        WRITE(NULOUT,'('' FORWARD DF FOR INITIAL FIELDS'')')
        IF (LRECURS) THEN
          ID= INT(MAX(0.,2.*NSTDFI*RTDFI-HWREC(2*NORDFI+3)))
        ELSE
          ID= INT(NSTDFI*RTDFI)
        ENDIF
        WRITE(NULOUT,
     &  '('' FILTERED FIELDS VALID AT INITIAL DATE +'',I6,''s'')') ID
        IF (.NOT.(LBIAS.OR.LINCR)) THEN
          NSTOP = 0
          WRITE(UNIT=NULOUT,FMT='('' NSTOP RESET TO 0 !!'')')
        ENDIF
      ENDIF
      IF (NEDFI.EQ.7)
     &  WRITE(NULOUT,'('' BACKWARD+FORWARD DFI FOR INITIAL FIELDS'')')
      WRITE(NULOUT,'('' '')')

      IF (NEDFI.EQ.0.OR.NEDFI.EQ.6) THEN
        WRITE(NULOUT,
     &  '('' NUMBER OF DFI TIMESTEPS:'',
     &    I3,'' TIME-STEP:'',F7.2)') 2*NSTDFI,RTDFI
      ELSEIF (NEDFI.EQ.1) THEN
        WRITE(NULOUT,
     &  '('' NUMBER OF DFI TIMESTEPS IN ONE DIRECTION :'',
     &    I3,'' TIME-STEP:'',F7.2)') NSTDFI,RTDFI
      ELSEIF (NEDFI.EQ.7) THEN
        WRITE(NULOUT,
     &  '('' NUMBER OF DFI TIMESTEPS IN ONE DIRECTION (ADIABATIC) :'',
     &    I3,'' TIME-STEP:'',F7.2)') 2*NSTDFIA,RTDFIA
        WRITE(NULOUT,
     &  '('' NUMBER OF DFI TIMESTEPS IN ONE DIRECTION ( DIABATIC) :'',
     &    I3,'' TIME-STEP:'',F7.2)') 2*NSTDFI,RTDFI
      ELSE
        WRITE(NULOUT,
     &  '('' NUMBER OF DFI TIMESTEPS IN ONE DIRECTION (ADIABATIC) :'',
     &    I3,'' TIME-STEP:'',F7.2)') NSTDFIA,RTDFIA
        WRITE(NULOUT,
     &  '('' NUMBER OF DFI TIMESTEPS IN ONE DIRECTION ( DIABATIC) :'',
     &    I3,'' TIME-STEP:'',F7.2)') NSTDFI,RTDFI
      ENDIF
      IF (NEDFI.GT.0.AND.LADIFH)
     &  WRITE(NULOUT,'('' HORIZONTAL DIFFUSION FOR ADIAB. TIMESTEPS'')')
      WRITE(NULOUT,'('' '')')

      IF (LRECURS) THEN
        IF (NTPDFI.EQ.1) WRITE(NULOUT,
     &     '('' A QUICK-START RECURSIVE FILTER OF ORDER '',I2,
     &     '' IS USED'')') NORDFI
        IF (NTPDFI.EQ.2) WRITE(NULOUT,
     &     '('' A FLAT-DELAY RECURSIVE FILTER OF ORDER '',I2,
     &     '' IS USED'')') NORDFI
        IF (NTPDFI.EQ.3) WRITE(NULOUT,
     &     '('' A BUTTERWORTH RECURSIVE FILTER OF ORDER '',I2,
     &     '' IS USED'')') NORDFI
        WRITE(NULOUT,
     &  '(''   CUT-OFF PERIOD='',F7.3,''h   DELAY (th.)='',F7.3,''h'',
     &    ''   DELAY (eff.)='',F7.3,''h   TIME-SPAN='',F7.3,''h'')')
     &  TAUC/ZH,HWREC(2*NORDFI+2)/ZH,HWREC(2*NORDFI+3)/ZH,ZSPAN/ZH
        WRITE(NULOUT,'('' BASIC DFI WEIGHTS :'')')
        WRITE(NULOUT,'(10E11.3E2)') (HWREC(J+1),J=0,NORDFI)
        WRITE(NULOUT,'(10E11.3E2)') (HWREC(J+NORDFI+1),J=1,NORDFI)

      ELSEIF (NTPDFI.EQ.4) THEN
        WRITE(NULOUT,'('' A DOLPH-CHEBYSHEV FILTER IS USED'')')
        WRITE(NULOUT,
     &  '(''   STOP-BAND EDGE='',F7.3,''h  TIME-SPAN='',F7.3,''h'')')
     &  TAUS/ZH,ZSPAN/ZH
        ZRI = .05
        LLD = NEDFI.EQ.7
        ZSP = FSPAND(TAUS,ZRI,LLD,RTDFI)
        WRITE(NULOUT,
     &  '(''   MINIMUM TIME-SPAN (r=.05) ='',F7.3,''h'')') ZSP*RTDFI/ZH

      ELSEIF (NTPDFI.EQ.3) THEN
        WRITE(NULOUT,'('' AN OPTIMAL FILTER IS USED'')')
        WRITE(NULOUT,
     &  '(''   STOP-BAND EDGE='',F7.3,''h  PASS-BAND EDGE='',F7.3,''h'',
     &    ''   CUT-OFF PERIOD='',F7.3,''h  TIME-SPAN='',F7.3,''h'')')
     &  TAUS/ZH,TAUP/ZH,TAUC/ZH,ZSPAN/ZH

      ELSE
        WRITE(NULOUT,'('' AN IDEAL LOW-PASS FILTER IS USED'')')
        WRITE(NULOUT,'(''   CUT-OFF PERIOD='',F7.3,''h'')') TAUC/ZH
        IF (NTPDFI.EQ.2) WRITE(NULOUT,'(''   LANCZOS WINDOW IS USED'')')
      ENDIF
      WRITE(NULOUT,'('' '')')

      IF (NEDFI.EQ.0)
     &  WRITE(NULOUT,'('' DFI WEIGHTS :'',/,(10E11.3E2))')
     &  (HWOPF(J),J=1,2*NSTDFI+1)
      IF (NEDFI.EQ.0 .AND. NSTDFIA.NE.NSTDFI)
     &  WRITE(NULOUT,'('' ADIAB. WEIGHTS :'',/,(10E11.3E2))')
     &  (HWOPFA(J),J=1,2*NSTDFIA+1)
      WRITE(NULOUT,'('' '')')

      RETURN
      END SUBROUTINE SUEDFI
