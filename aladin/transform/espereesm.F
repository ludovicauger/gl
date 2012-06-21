      SUBROUTINE ESPEREESM(KFLSUR,KFLEV,PSPEC,PREEL)

!**** *ESPEREESM* -Inverse transform to Grid-point space

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *ESPEREESM(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                       (NFLEV for 3D fields and 1 for 2D)
!           PSPEC(KFLSUR,NSEFRE)       : spectral input array
!           PREEL(NBDYSZ,KFLEV) : grid point output array


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!              EZERO   - set a whole array to zero
!              ESPWKB  - interface from spectral array to working array
!              FFT99   - interface to FFT991 (see ECLIB documentation)
!              EASREB0 - interface from working array to gridpoint array

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-06
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NDLSUR   ,NDLSM    ,NMSMAX   ,NSPEC2G  ,NDSUR1
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NFFTCR   ,LMESSP
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NBDYSZG
      USE YOMFFT   , ONLY : NFFTW
      USE YEMFFT   , ONLY : TRIGSE   ,NFAXE    ,TRIGSG   ,NFAXG

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2G),PREEL(NBDYSZG,KFLEV)
      REAL ZFFT(NDGLSUR,KFLEV*2)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZWORKE(NDGLSUR*NFFTW*NFFTCR)
      INTEGER IGTAGP(NDGSAG:NDGENG)

      INTERFACE
#include "eprfi1b0.h"
      END INTERFACE
!      -----------------------------------------------------------

      IROF=1
      DO JGL=NDGSAG,NDGENG
        IGTAGP(JGL)=IROF
        IROF=IROF+NDLON+NDSUR1
      ENDDO

!     1.    INVERSE FOURIER TRANSFORM MERIDIONALLY
!     ----------------------------------------------


!*       1.1   SET TO ZERO THE LOCAL ARRAY FOR THE MERIDIONAL FFT



!*       1.2   INTERFACE BETWEEN THE SPECTRAL ARRAYS AND WORKING ARRAYS

      DO JM=0,NMSMAX

        ZFFT(1:NDGLSUR,1:KFLEV*2)=0.0
        KFIRST=1
        CALL EPRFI1B0(JM,ZFFT,PSPEC,KFIRST,KFLEV)


!        1.3.  INVERSE MERIDIONAL FFT

        CALL FFT99(ZFFT,ZWORKE,TRIGSE,NFAXE,1,NDGLSUR,NDGLG
     &   ,KFLEV*2,1)

!        1.4.  INTERFACE BETWEEN THE WORKING ARRAY AND THE GRID POINT ARRAY


!    IMD=2*IM1, BECAUSE IN EASREB0 THE GRID-POINT ARRAY STARTS AT ZERO

        IMD=2*JM
        IGD=1
        CALL EASREB0(KFLEV,JM,PREEL,ZFFT,IGTAGP)
!C
      ENDDO

!     ------------------------------------------------------------------

!     2.    RESET TO 0 OUTSIDE TRUNCATION.
!     ------------------------------------


      ISL=1
      IEL=NDGLG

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

!     3.    INVERSE FOURIER TRANSFORMS.
!     ---------------------------------
      

      DO JGL=ISL,IEL
        CALL FFT99(PREEL(1+IGTAGP(JGL),1),ZWORK,TRIGSG(1,JGL),
     &   NFAXG(1,JGL),1,NBDYSZG,NLOENG(JGL),KFLEV,1)
      ENDDO
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ESPEREESM
