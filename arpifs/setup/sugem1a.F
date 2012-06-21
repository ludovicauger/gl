      SUBROUTINE SUGEM1A


      USE YOMARG   , ONLY : NULOEN   ,NUMEN    ,NARGS    ,NUHTYP   ,
     &            NUSTTYP  ,USTRET   ,UMUCEN   ,ULOCEN
      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDGSUR   ,NDGSAG   ,
     &            NDGENG   ,NDLON    ,NSMAX    ,NCMAX    ,NTMAX
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NSTTYP   ,NHTYP    ,
     &            RMUCEN   ,RLOCEN   ,RSTRET   ,TEQREF   ,RNLGINC
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NQUAD    ,NPRINTLEV,
     &            LRPOLE   ,LOUTPUT
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMNMIA  , ONLY : LRPIMP   ,LTRANS   ,LNOINI

#ifdef DOC

!**** *SUGEM1A*  - Initialize geometry parameters - first part

!     Purpose.
!     --------
!           Initialize geometry

!**   Interface.
!     ----------
!        *CALL* *SUGEM1A

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        See #include below

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                   SUGAW  -  calculate Gaussian latitudes
!                   SUFFTP -  initialize possible numbers for FFT's
!                   SURGRI -  read NLOEN on namelist
!                   SUNMEN -  initialize NMENG
!                   Is called by SU0YOMB
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-07-05 P.Courtier : NDGLU
!        Modified : 92-03-18 P.Courtier : read nloen from namrgri
!        Modified : 92-05-07 J.J. Morcrette: ECMWF physics
!        Modified : 92-07-02 R. Bubnova: RATATH, RATATX
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified : 93-03-19 D. Giard : tests on LTRANS, NCMAX, NTMAX
!        Modified : 93-03-30 R. El Khatib : new computation of NMEN
!        Modified : 93-04-30 D. Giard : computation of R4JP,RC2P1,RC2M1,
!                                       RCOR0,RCOR1,RCOR2
!        Modified by R. El Khatib  :93-05-06 Set-up through command line
!        Modified : 94-02-03 R. El Khatib : Leg. polynomials for I/O 's as
!                                           argument
!        Modified by J.M. Piriou:93-11-15 Set-up convective truncation threshold
!        Modified by J.M. Piriou:94-01-18 Set-up truncation threshold
!                         for inhibating convection.
!        Modified by R. El Khatib  :94-04-29 NMEN computed in a specific
!                                            subroutine SUNMEN
!        Modified by M. Tolstykh: 94-08-31 Set-up for CUD interpolation
!        Modified by K. YESSAD (MARCH 1995): Extra-latitudes computations
!                 according to value of NDGSUR and LRPOLE only.
!        Modified by MPP Group ECMWF 95-10-01 Distributed Memory version
!        Modified : 95-11-16 Ryad El Khatib (Fullpos LFPART2 without arguments)
!        Modified : 96-02-16 Ryad El Khatib (increment parameter for the non-linearity of the grid)
!        Modified 97-04-17 by J.M. Piriou: TEQREF default value.
!        Modified 97-09-09 by K. YESSAD: cleaning for cy18. Correction of
!                 bugs and false comments.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

#include "namgem.h"
!     ------------------------------------------------------------------
!     IFFTP0(J) : 0 ===> possible to use J for the FFT 's
!                 1 ===> not possible
      INTEGER IFFTP0(NDLON)

      INTEGER IDGLU(0:NSMAX,NDGSAG:NDGNH)
      DOUBLE PRECISION DLMU(NDGLG)
      REAL ZSQM2(NDGSAG:NDGENG),ZW(NDGLG)
#include "fcdble.h"
!     ------------------------------------------------------------------
!*       1.    Initialize YOMGEM.
!              ------------------


!*    1.1   SET DEFAULT VALUES.

      TEQREF=760.

!        1.1.1 Set implicit default values

      IF (NARGS.NE.0.OR.LFPART2) THEN
        RMUCEN =UMUCEN
        RLOCEN =ULOCEN
        RSTRET =USTRET
        NSTTYP =NUSTTYP
        NHTYP  =NUHTYP
        RNLGINC=999.
      ELSE
        RMUCEN =1.
        RLOCEN =0.
        RSTRET =1.
        NSTTYP =1
        NHTYP  =0
        RNLGINC=1.
      ENDIF

!        1.1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
        LLGRID=NSMAX.GT.(NDLON+3)/3
        IF (LLGRID) THEN 
          RNLGINC=0.
        ELSE
          RNLGINC=1.
        ENDIF 
      ELSE
        IF ((NCONF.EQ.911).OR.(NCONF.EQ.912)) NHTYP=0
        IF ((NCONF.EQ.951).OR.(NCONF.EQ.952)) NHTYP=0
      ENDIF


!*    1.2 MODIFY VALUES

!        1.2.1  READ NAMELIST.

      CALL POSNAM(NULNAM,'NAMGEM')
      READ(NULNAM,NAMGEM)

!        1.2.2  OVERWRITE NAMELIST WITH COMMAND LINE ARGUMENTS
      IF (NARGS.NE.0.OR.LFPART2) THEN
        IF (RSTRET.NE.USTRET) THEN
          RSTRET=USTRET
          WRITE(NULERR,*) 'RSTRET  OVERWRITTEN BY COMAND LINE'
        ENDIF
        IF (RMUCEN.NE.UMUCEN) THEN
          RMUCEN=UMUCEN
          WRITE(NULERR,*) 'RMUCEN  OVERWRITTEN BY COMAND LINE'
        ENDIF
        IF (RLOCEN.NE.ULOCEN) THEN
          RLOCEN=ULOCEN
          WRITE(NULERR,*) 'RLOCEN  OVERWRITTEN BY COMAND LINE'
        ENDIF
        IF ((NCONF.NE.911).AND.(NCONF.NE.912)
     &   .AND.(NCONF.NE.951).AND.(NCONF.NE.952)) THEN
          IF (NHTYP.NE.NUHTYP) THEN
            NHTYP=NUHTYP
            WRITE(NULERR,*) 'NHTYP  OVERWRITTEN BY COMAND LINE'
          ENDIF
        ENDIF
        IF (NSTTYP.NE.NUSTTYP) THEN
          NSTTYP=NUSTTYP
          WRITE(NULERR,*) 'NSTTYP  OVERWRITTEN BY COMAND LINE'
        ENDIF
        IF (.NOT.LECMWF.AND.RNLGINC.NE.999.) THEN
          RNLGINC=999.
          WRITE(NULERR,*) 'RNLGINC OVERWRITTEN BY COMAND LINE'
        ENDIF
      ENDIF

!        1.2.3  RESET VARIABLES AND TEST

      IF (LEPHYS.AND.NSTTYP.NE.1) THEN
        WRITE(UNIT=NULOUT,
     &   FMT='('' ERROR NSTTYP MUST BE 1 IF LEPHYS=.TRUE.'')')
        CALL ABOR1(' SUGEM1A ')
      ENDIF

      IF (NCONF.NE.911.AND.NCONF.NE.912.AND.NSTTYP.EQ.1) THEN
        RMUCEN=1.
        RLOCEN=0.
      ENDIF

      IF ((NCONF.EQ.911).OR.(NCONF.EQ.912)) NHTYP=0

      WRITE(UNIT=NULOUT,FMT='('' NSTTYP = '',I6,
     &      '' RMUCEN = '',E13.7,'' RLOCEN = '',E13.7,
     &      '' RSTRET = '',E13.7)')NSTTYP,RMUCEN,RLOCEN,RSTRET
      WRITE(UNIT=NULOUT,FMT='('' NHTYP  = '',I6)') NHTYP
      WRITE(UNIT=NULOUT,FMT='('' RNLGINC  = '',E13.7)') RNLGINC

!*    1.3   CHECK LOGICAL SWITCHES IN YOMNMIA

! RSTRET < 1. not allowed
      IF ((RSTRET-1.).LT.-1.E-14)
     & CALL ABOR1( ' RSTRET < 1. NOT ALLOWED, CHANGE THE POLE !')
! No stretching or rotation : normal modes on transformed sphere not allowed
      IF (ABS(RSTRET-1.).LT.1.E-14 .OR. NSTTYP.NE.1 .OR. LRPIMP) THEN
        IF (.NOT.LNOINI .AND. LTRANS)
     &   CALL ABOR1(' LTRANS=.T. NOT ALLOWED !')
      ENDIF
! Normal modes are to be used in config. 1
      IF (NCONF.EQ.1 .AND. .NOT.LNOINI) THEN
! No stretching
        IF (ABS(RSTRET-1.).LT.1.E-14) THEN
          IF (NTMAX.NE.NSMAX)
     &      CALL ABOR1(' IF NO STRETCHING NTMAX=NSMAX !')
          IF (NCMAX.NE.NSMAX)
     &      CALL ABOR1(' IF NO STRETCHING NCMAX=NSMAX !')
        ELSE
! Stretching
          IF (NTMAX.GT.NSMAX+10) CALL ABOR1(' CHECK NTMAX !')
          IF (LTRANS .AND. NTMAX.NE.NCMAX)
     &      CALL ABOR1(' NNMI ON TRANSF. SPHERE REQUIRES NTMAX=NCMAX !')
          IF (.NOT.LTRANS.AND.NCMAX.LT.NINT(RSTRET*NSMAX))
     &      WRITE(NULOUT,FMT='('' WARNING : NCMAX < RSTRET*NSMAX !'')')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       3.    Initialize NLOENG and NMENG.
!              --------------------------


!*    3.1   Preparations

      CALL SUGAW(-999,NQUAD,NDGLG,ZSQM2(1),DLMU,ZW)
      DO JGL = 1, NDGLG
        ZSQM2(JGL)=SNGL(DSQRT(1.D0-DLMU(JGL)*DLMU(JGL)))
      ENDDO
      IF (NDGSAG.LE.-1) THEN
        IF (LRPOLE) THEN
          ZSQM2(0)=0.
          ZSQM2(NDGLG+1)=0.
!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR = 2, NDGSUR
            ZSQM2(1-JGLSUR)=ZSQM2(JGLSUR-1)
          ENDDO
!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR = 2, NDGSUR
            ZSQM2(NDGLG+JGLSUR)=ZSQM2(NDGLG+2-JGLSUR)
          ENDDO
        ELSE
!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR = 1, NDGSUR
            ZSQM2(1-JGLSUR)=ZSQM2(JGLSUR)
          ENDDO
!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR = 1, NDGSUR
            ZSQM2(NDGLG+JGLSUR)=ZSQM2(NDGLG+1-JGLSUR)
          ENDDO
        ENDIF
      ENDIF

!*    3.2   Initialize NLOENG, NHTYP = 0
      IF (NHTYP.EQ.0) THEN
        DO JGL = NDGSAG, NDGENG
          NLOENG(JGL)=NDLON
        ENDDO

!*    3.3   Initialize NLOENG, NHTYP = 1
      ELSEIF (NHTYP.EQ.1) THEN

        CALL SUFFTP(NDLON,IFFTP0)
        WRITE(UNIT=NULOUT,FMT='('' NUMBERS ALLOWED FOR THE FFTS '')')
        WRITE(UNIT=NULOUT,FMT='(10(1X,I4,'':'',I2))')
     &   (J,IFFTP0(J),J=1,NDLON)

        DO JGL = NDGSAG, NDGENG
          ILOEN = REAL(NDLON)*ZSQM2(JGL) + 1.
          DO J = 1, NDLON
            ILOEN = MIN(ILOEN,NDLON)
            IF (IFFTP0(ILOEN).EQ.0) THEN
              NLOENG(JGL) = ILOEN
              GOTO 335
            ELSE
              ILOEN = ILOEN + 1
            ENDIF
          ENDDO
 335      CONTINUE
          IF (ILOEN.GT.NDLON) THEN
            CALL ABOR1(' SUGEM1A ')
          ENDIF
        ENDDO

        IF (NDGSAG.LE.-1) THEN
          IF (LRPOLE) THEN
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR = 2, NDGSUR
              NLOENG(1-JGLSUR)=NLOENG(JGLSUR-1)
              NLOENG(NDGLG+JGLSUR)=NLOENG(NDGLG+2-JGLSUR)
            ENDDO
          ELSE
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR = 1, NDGSUR
              NLOENG(1-JGLSUR)=NLOENG(JGLSUR)
              NLOENG(NDGLG+JGLSUR)=NLOENG(NDGLG+1-JGLSUR)
            ENDDO
          ENDIF
        ENDIF

!*    3.4   Initialize NLOENG from namelist namgem1, NHTYP = 2
      ELSEIF (NHTYP.EQ.2) THEN
        IF (NARGS.NE.0.OR.LFPART2) THEN
          DO J = 1, (NDGLG+1)/2
            NLOENG(J)=NULOEN(J)
          ENDDO
          DO J = (NDGLG+1)/2+1, NDGLG
            NLOENG(J)=NULOEN(NDGLG-J+1)
          ENDDO
          IF (NDGSAG.LE.0) THEN
            NLOENG(0)=NLOENG(1)
            NLOENG(NDGLG+1)=NLOENG(NDGLG)
          ENDIF
        ELSE
          CALL SURGRI(NULNAM,NULOUT,NDGLG,NDGSAG,NDGENG,NLOENG)
        ENDIF

        IF (NDGSAG.LE.-1) THEN
          IF (LRPOLE) THEN
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR = 2, NDGSUR
              NLOENG(1-JGLSUR)=NLOENG(JGLSUR-1)
              NLOENG(NDGLG+JGLSUR)=NLOENG(NDGLG+2-JGLSUR)
            ENDDO
          ELSE
!DIR$ IVDEP
!OCL NOVREC
            DO JGLSUR = 1, NDGSUR
              NLOENG(1-JGLSUR)=NLOENG(JGLSUR)
              NLOENG(NDGLG+JGLSUR)=NLOENG(NDGLG+1-JGLSUR)
            ENDDO
          ENDIF
        ENDIF
      ELSE
        WRITE(UNIT=NULOUT,FMT='('' ERROR NHTYP '')')
        CALL ABOR1(' SUGEM1A ')
      ENDIF

!*    3.5   initialisation NMEN
      IF (.NOT.LECMWF.AND.(NARGS.NE.0.OR.LFPART2)) THEN
        DO J = 1, (NDGLG+1)/2
          NMENG(J)=NUMEN(J)
        ENDDO
        DO J = (NDGLG+1)/2+1, NDGLG
          NMENG(J)=NUMEN(J)
        ENDDO
        IF (NDGSAG.LE.0) THEN
          NMENG(0)=NMENG(1)
          NMENG(NDGLG+1)=NMENG(NDGLG)
        ENDIF

        IF (NDGSAG.LE.-1) THEN
          IF (LRPOLE) THEN
!DIR$ IVDEP
            DO JGLSUR = 2, NDGSUR
              NMENG(1-JGLSUR)=NMENG(JGLSUR-1)
              NMENG(NDGLG+JGLSUR)=NMENG(NDGLG+2-JGLSUR)
            ENDDO
          ELSE
!DIR$ IVDEP
            DO JGLSUR = 1, NDGSUR
              NMENG(1-JGLSUR)=NMENG(JGLSUR)
              NMENG(NDGLG+JGLSUR)=NMENG(NDGLG+1-JGLSUR)
            ENDDO
          ENDIF
        ENDIF
      ELSE
        CALL SUNMEN(NSMAX,NHTYP,NDGLG,NLOENG,ZSQM2,NDGSAG,NDGENG,LRPOLE,
     &              NMENG,RNLGINC)
      ENDIF

!*    3.6   Prints NLOENG, NMENG
      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JGL,NLOENG,NMENG) '')')
        WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')
     &       (JGL,NLOENG(JGL),NMENG(JGL),JGL=NDGSAG,NDGENG)
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGEM1A
