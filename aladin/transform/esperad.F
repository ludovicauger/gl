      SUBROUTINE ESPERAD(KFLSUR,KFLEV,PSPEC,PREEL,LGLOBAL)

!**** *ESPERAD* -Inverse transform to Grid-point space - adjoint

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *ESPERAD((KFLSUR,KFLEV,PSPEC,PREEL)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                       (NFLEV for 3D fields and 1 for 2D)
!           PSPEC(KFLSUR,NSEFRE)       : spectral input array
!           PREEL(0:NDLSM,KFLEV,NDGL) : grid point output array


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!              EASREB0AD - interface from working array to gridpoint array (AD)
!              FFT99AD   - interface to FFT991 (see ECLIB documentation) (AD)
!              EPRF1BAD  - interface from spectral array to working array (AD)

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-13 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ESPEREESM)
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NDLSUR   ,NDLSM    ,NMSMAX   ,NSPEC2   ,NDSUR1
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NFFTCR   ,LMESSP
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NBDYSZG
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YEMFFT   , ONLY : TRIGSE   ,NFAXE

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZG,KFLEV)
      REAL ZFFT(NDGLSUR,KFLEV*2)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZWORKE(NDGLSUR*NFFTW*NFFTCR)
      INTEGER IGTAGP(NDGSAG:NDGENG)

      INTERFACE
#include "eprfi1b0ad.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       0.    Temporary special interface to DM version

      IF (LMESSP.AND..NOT.LGLOBAL) THEN
        CALL ESPEREEDM(KFLSUR,KFLEV,PSPEC,PREEL)
        RETURN
      ENDIF

      IROF=1
      DO JGL=NDGSAG,NDGENG
        IGTAGP(JGL)=IROF
        IROF=IROF+NDLON+NDSUR1
      ENDDO

      ISL=1
      IEL=NDGLG

!     3.    INVERSE FOURIER TRANSFORMS.
!     ---------------------------------

      DO JGL=ISL,IEL
        CALL FFT99AD(PREEL(1+IGTAGP(JGL),1),ZWORK,TRIGS(1,JGL),
     &   NFAX(1,JGL),1,NBDYSZG,NLOENG(JGL),KFLEV,1)
      ENDDO
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!     2.    RESET TO 0 OUTSIDE TRUNCATION.
!     ------------------------------------


      DO JGL=ISL,IEL
        DO JFIE=1,KFLEV
          DO JM=2*(NMENG(JGL)+1)+1,NDLSM
            PREEL(JM+IGTAGP(JGL),JFIE)=0.
          ENDDO
        ENDDO
      ENDDO
      DO JGL=ISL,IEL
        DO JFIE=1,KFLEV
          PREEL(0+IGTAGP(JGL),JFIE)=0.
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!     1.    INVERSE FOURIER TRANSFORM MERIDIONALLY
!     ----------------------------------------------


!*       1.1   SET TO ZERO THE LOCAL ARRAY FOR THE MERIDIONAL FFT


      DO JM=0,NMSMAX

        ZFFT(1:NDGLSUR,1:KFLEV*2)=0.0


!        1.4.  INTERFACE BETWEEN THE WORKING ARRAY AND THE GRID POINT ARRAY


!    IMD=2*IM1, BECAUSE IN EASREB0 THE GRID-POINT ARRAY STARTS AT ZERO

        IMD=2*JM
        IGD=1
        CALL EASREB0AD(KFLEV,JM,PREEL,ZFFT,IGTAGP)
!C

!        1.3.  INVERSE MERIDIONAL FFT

        CALL FFT99AD(ZFFT,ZWORKE,TRIGSE,NFAXE,1,NDGLSUR,NDGLG
     &   ,KFLEV*2,1)

!*       1.2   INTERFACE BETWEEN THE SPECTRAL ARRAYS AND WORKING ARRAYS


        KFIRST=1
        CALL EPRFI1B0AD(JM,ZFFT,PSPEC,KFIRST,KFLEV)

      ENDDO

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE ESPERAD
