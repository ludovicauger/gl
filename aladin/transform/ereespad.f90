      SUBROUTINE EREESPAD(KFLSUR,KFLEV,PSPEC,PREEL,LGLOBAL)

!**** *EREESPAD* -Direct transform to spectral harmonics - adjoint

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *EREESPAD(KFLSUR,KFLEV,PSPEC,PREEL)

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
!              EUPDSPBAD - interface from working array to spectral array (AD)
!              FFT99AD   - from ECLIB (see ECLIB documentation) (AD)
!              EPRFIB0AD - interface from gridpoint array to working array (AD)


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
!                            according to ARPEGE (based on EREESPESM)
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NDLSUR   ,NDLSM    ,NMSMAX   ,NSPEC2   ,NDSUR1
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NFFTCR   ,LMESSP
      USE YOMGEM   , ONLY : NLOEN    ,NMENG    ,NBDYSZG
      USE YOMFFT   , ONLY : TRIGS    ,NFAX     ,NFFTW
      USE YEMFFT   , ONLY : TRIGSE   ,NFAXE

      IMPLICIT LOGICAL(L)

      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZG,KFLEV)
      REAL ZFFT(NDGLSUR,KFLEV*2)
      REAL ZWORK(NDLSUR*NFFTW*NFFTCR)
      REAL ZWORKE(NDGLSUR*NFFTW*NFFTCR)
      INTEGER IGTAGP(NDGSAG:NDGENG)

      INTERFACE
#include "eupdspb0ad.h"
#include "eprfib0ad.h"
      END INTERFACE
!     ------------------------------------------------------------------
!*       0.    Temporary special treatment for DM version

      IF (LMESSP.AND..NOT.LGLOBAL) THEN
        CALL EREESPEDM(KFLSUR,KFLEV,PSPEC,PREEL)
        RETURN
      ENDIF

      IROF=1
      DO JGL=NDGSAG,NDGENG
        IGTAGP(JGL)=IROF
        IROF=IROF+NDLON+NDSUR1
      ENDDO

!     ------------------------------------------------------------------

!*       3.    DIRECT FOURIER TRANSFORM MERIDIONALLY
!              --------------------------------------


!*       3.1   SET TO ZERO THE LOCAL ARRAYS FOR THE MERIDIONAL FFT



      DO JM=0,NMSMAX

        ZFFT(1:NDGLSUR,1:KFLEV*2)=0.0


!*      3.4.  INTERFACE BETWEEN THE WORKING ARRAYS AND THE SPECTRAL ARRAYS


        CALL EUPDSPB0AD(JM,1,KFLEV,ZFFT,PSPEC)


!*       3.3   THE TRANSFORM

        CALL FFT99AD(ZFFT,ZWORKE,TRIGSE,NFAXE,1,NDGLSUR
     &   ,NDGLG,KFLEV*2,-1)



!*       3.2   INTERFACE BETWEEN GRID POINT ARRAY AND WORKING ARRAY


!     IMD=2*IM1,BECAUSE IN EPRFIB0 THE GRID-POINT ARRAY STARTS AT ZERO

        IMD=2*JM
        IGD=1
        CALL EPRFIB0AD(KFLEV,JM,PREEL,ZFFT,IGTAGP)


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


!*       1.    DIRECT FOURIER TRANSFORM ZONALLY
!              ---------------------------------

      DO JGL=1,NDGLG
        CALL FFT99AD(PREEL(1+IGTAGP(JGL),1),ZWORK,TRIGS(1,JGL),
     &   NFAX(1,JGL),1,NBDYSZG,NLOEN(JGL),KFLEV,-1)
      ENDDO
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE EREESPAD
