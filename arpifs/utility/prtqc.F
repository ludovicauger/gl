      SUBROUTINE PRTQC(KDIM1,KDIM2,KDIM3
     &                ,KOBS,KSET,KCOUNT,KOBTYPE,CDPAR
     &                ,PDEP,POM1DEP,POM1DEPQC,PSTDEV,PPO,PQCW)
!*
!****-------------------------------------------------------------------
!**** *PRTQC* - DIAGNOSTIC PRINT OF QC-INFORMATION
!****
!**** E. ANDERSSON            ECMWF          21/09/95
!****
!***  PURPOSE : LOOPS THROUGH ONE OBSERVATION ONE PARAMETER AT A TIME
!***  -------   PRINTS QC INFORMATION

!**   INTERFACE
!     ---------

!        PRTQC IS CALLED FROM UPPERAIR AND SURFACEO

!**   MODIFICATIONS
!     -------------
!     E.Andersson     96/11/26 : Dimensions passed as arguments

!     ------------------------------------------------------------------

      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMOBSET , ONLY : MABNOB
      USE YOMCMHDR , ONLY : NCMSID   ,NCMLAT   ,NCMLON
      USE YOMCOSJO , ONLY : NQCPRTF  ,RQCPRTL
      USE YOMANCS  , ONLY : RDEGREES
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL

      IMPLICIT LOGICAL(L)

      CHARACTER(LEN=8) CLQC(4),CLSTNID
      CHARACTER(LEN=3) CDPAR
      LOGICAL LLPRT

!   PDEP     : (OBS-MODEL)/SIGMA
!   POM1DEP  : CONTAINS THE TERM O-1*(OBS-MODEL)
!   POM1DEPQC: CONTAINS THE TERM O-1*(OBS-MODEL) with QC
!   PQCW     : VARIATION QC WEIGHT (between 0 and 1) - a diagnostic
!   PSTDEV   : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS.

      REAL,    DIMENSION(KDIM3)       ::  PDEP,POM1DEP,POM1DEPQC
     &                                   ,PQCW,PSTDEV
      REAL,    DIMENSION(KDIM1,KDIM2) :: PPO
      INTEGER, DIMENSION(KDIM1)       :: KCOUNT


!*          1.0   LOOP THROUGH ONE OBSERVATION, ONE PARAMETER
!*    RQCPRTL can be used to print only the worst rejections
!*    NQCPRTF controls for which simulations printing will occur

      IF((MOD(NSIM4D,NQCPRTF).EQ.0 .OR. NSIM4D.EQ.NSIM4DL)
     &   .AND. NDIAG.NE.0) THEN
        LLPRT=.FALSE.
        DO J=1,KCOUNT(KOBS)
          LLPRT=LLPRT .OR. PQCW(J).LE.RQCPRTL
        ENDDO

        IF(LLPRT) THEN
          IABNOB = MABNOB(KOBS,KSET)
          ICURPO = MOBPNT(IABNOB)
          DO J=1,KCOUNT(KOBS)
            CLQC=(/'REJECTED','WRONG?  ','SUSPECT ','ACCEPTED'/)
            ICLQC=MAX(MIN(INT(PQCW(J)/0.25)+1,4),1)

            CALL RTOC(ROBSAR(ICURPO+NCMSID),CLSTNID,8)

            WRITE(NULOUT,
     &    '(1x,a,i2,1x,a8,2f8.2,f9.1,1x,a3,i4,2f10.2,3x,4f6.2,1x,a)')
     &      ' QC: ',KOBTYPE,CLSTNID
     &             ,ROBSAR(ICURPO+NCMLAT)*RDEGREES
     &             ,ROBSAR(ICURPO+NCMLON)*RDEGREES
     &             ,PPO(KOBS,J)
     &             ,CDPAR,NSIM4D
     &             ,PSTDEV(J),PDEP(J)*PSTDEV(J)
     &             ,PDEP(J),POM1DEP(J),POM1DEPQC(J)
     &             ,PQCW(J),CLQC(ICLQC)
          ENDDO
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE PRTQC
