      SUBROUTINE MVTEND(PVOR,PDIV,PT,PSP)


      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NSMAX    ,NTMAX    ,
     &            NTPEC2
      USE YOMSPTT  , ONLY : SPTVOR   ,SPTDIV   ,SPTT     ,SPTSP
      USE YOMLAP   , ONLY : NATM0
      USE YOMMP    , ONLY : MYSETA   ,NPROCM

#ifdef DOC

!**** *MVTEND* - COPYING SPECTRAL TENDENCIES WHEN NTMAX > NSMAX .

!     PURPOSE.   TO COPY SPECTRAL TENDENCIES IN CASE OF STRETCHING
!     --------    (USED IN NONLINEAR NORMAL MODE INITIALIZATION)

!**   INTERFACE.
!     ----------
!        *CALL* *MVTEND(PVOR,PDIV,PT,PSP)*

!        EXPLICIT ARGUMENTS :  PVOR : ARRAY RECEIVING SPTVOR
!        --------------------  PDIV : ..... ......... SPTDIV
!                              PT   : ..... ......... SPTT
!                              PSP  : ..... ......... SPTSP

!        IMPLICIT ARGUMENTS :  YOMSPT (SPTVOR,SPTDIV,SPTT,SPTSP)
!        --------------------  (spectral tendencies)

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. Giard  * METEO-FRANCE *

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-03-19
!        D. GIARD : 93-04-05  case NFTHER=0
!        D. GIARD : 93-05-13  tendencies up to NSMAX+1 for vor,div
!      L. ISAKSEN : 93-05-13? Reordering of spectral arrays
!        D. Giard : 95-08-30  corrections
!      L. ISAKSEN : 96-02-20  NFLEV --> NFLEVL, cleaning
!***************************************************************************
#endif
      IMPLICIT LOGICAL(L)

      REAL PVOR(NFLEVL,NTPEC2), PDIV(NFLEVL,NTPEC2), PT(NFLEVL,NTPEC2)
      REAL PSP(NTPEC2)

!*  1. vor=div=0 for m=n=0

      IF (MYSETA.EQ.NPROCM(0)) THEN 
        DO JK=1,NFLEVL
          SPTVOR(JK,NATM0(0))= 0.
          SPTDIV(JK,NATM0(0))= 0.
        ENDDO
      ENDIF

!*  2. From m=0 to NTMAX and n=m to NTMAX

      DO JK=1,NFLEVL
        DO J=1,NTPEC2
          PVOR(JK,J)= SPTVOR(JK,J)
          PDIV(JK,J)= SPTDIV(JK,J)
          IF (NFTHER.GE.1) PT(JK,J)= SPTT(JK,J)
        ENDDO
      ENDDO
      DO J=1,NTPEC2
        PSP(J)= SPTSP(J)
      ENDDO

      IF (NSMAX.LT.NTMAX) THEN

!*  3. Vorticity and divergence reset to 0. for n > NSMAX , m <= NSMAX

        DO JM=0,NSMAX
          DO JIR=0,1
            DO JN=NSMAX+1,NTMAX
              I=NATM0(JM)+(JN-JM)*2+JIR
              DO JK=1,NFLEVL
                PVOR(JK,I)= 0.
                PDIV(JK,I)= 0.
              ENDDO
            ENDDO
          ENDDO
        ENDDO

!*  4. Fields reset to 0. for m > NSMAX 

        DO JK=1,NFLEVL
          DO J=NATM0(NSMAX+1),NTPEC2
            PVOR(JK,J)= 0.
            PDIV(JK,J)= 0.
            IF (NFTHER.GE.1) PT(JK,J)= 0.
          ENDDO
        ENDDO
        DO J=NATM0(NSMAX+1),NTPEC2
          PSP(J)= 0.
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE MVTEND
