      SUBROUTINE EREESPESM(KFLSUR,KFLEV,PSPEC,PREEL)

!**** *EREESPESM* -Direct transform to spectral harmonics

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *EREESPESM(KFLSUR,KFLEV,PSPEC,PREEL)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                        (NFLEV for 3D fields, 1 for 2D fields)
!           PSPEC(KFLSUR,NSEFRE)       : spectral array (output)
!           PREEL(0:NDLSM,KFLEV,NDGL) : grid point array (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                FFT99   - from ECLIB (see ECLIB documentation)
!                EZERO   - set a whole array to zero
!                EPRFIB0 - interface from gridpoint array to working array
!                EWKSPB  - interface from working array to spectral array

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
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR),ZWORKE(NDGLSUR*NFFTW*NFFTCR)
      INTEGER IGTAGP(NDGSAG:NDGENG)

      INTERFACE
#include "eupdspb0.h"
#include "eprfib0.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       0. Some initialisations 

      IROF=1
      DO JGL=NDGSAG,NDGENG
        IGTAGP(JGL)=IROF
        IROF=IROF+NDLON+NDSUR1
      ENDDO

!     ------------------------------------------------------------------

!*       1.    DIRECT FOURIER TRANSFORM ZONALLY
!              ---------------------------------

      DO JGL=1,NDGLG
        CALL FFT99(PREEL(1+IGTAGP(JGL),1),ZWORK,TRIGSG(1,JGL),
     &   NFAXG(1,JGL),1,NBDYSZG,NLOENG(JGL),KFLEV,-1)
      ENDDO
!     ------------------------------------------------------------------

!     2.    RESET TO 0 OUTSIDE TRUNCATION.
!     ------------------------------------

      DO JGL=1,NDGLG
        DO JFIE=1,KFLEV
          DO JM=2*(NMENG(JGL)+1)+1,NDLSM
            PREEL(JM+IGTAGP(JGL),JFIE)=0.
          ENDDO
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!*       3.    DIRECT FOURIER TRANSFORM MERIDIONALLY
!              --------------------------------------


!*       3.1   SET TO ZERO THE LOCAL ARRAYS FOR THE MERIDIONAL FFT




!*       3.2   INTERFACE BETWEEN GRID POINT ARRAY AND WORKING ARRAY


!     IMD=2*IM1,BECAUSE IN EPRFIB0 THE GRID-POINT ARRAY STARTS AT ZERO

      DO JM=0,NMSMAX

        ZFFT(1:NDGLSUR,1:KFLEV*2)=0.0
        IMD=2*JM
        IGD=1
        CALL EPRFIB0(KFLEV,JM,PREEL,ZFFT,IGTAGP)

!*       3.3   THE TRANSFORM

        CALL FFT99(ZFFT,ZWORKE,TRIGSE,NFAXE,1,NDGLSUR,NDGLG,KFLEV*2,-1)


!*      3.4.  INTERFACE BETWEEN THE WORKING ARRAYS AND THE SPECTRAL ARRAYS


        CALL EUPDSPB0(JM,1,KFLEV,ZFFT,PSPEC)

      ENDDO


      RETURN
      END SUBROUTINE EREESPESM
