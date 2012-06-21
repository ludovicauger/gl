      SUBROUTINE SUECGES


      USE YOMDIM   , ONLY : NFLEV    ,NSPEC2
      USE YOMCT0   , ONLY : NCONF    ,LELAM
      USE YOMLUN   , ONLY : NULOUT
      USE YOMJG    , ONLY : LJBENER  ,LFGNMI
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMSP    , ONLY : SP7VOR   ,SP7DIV   ,SP7T     ,SP7Q     ,
     &            SP7O3    ,SP7W     ,SP7S     ,SP7SPD   ,SP7SVD   ,
     &            SP7SV    ,SP7SP    ,SPOR     ,SP7OR
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMNMIA  , ONLY : NITNMI
      USE YEMSP    , ONLY : SP7UB    ,SP7VB

#ifdef DOC

!**** *SUECGES*  - Initializes the processing for the first guess constaint.
!****            - ECMWF version.

!     Purpose.
!     --------
!           Initializes the processing for the first guess constraint.
!           - ECMWF version.

!**   Interface.
!     ----------
!        *CALL* *SUECGES

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        The first guess field is read in. The forecast error variances are
!        read in. The forecast errors are interpolated in the horizontal to
!        the model grid. Surface pressure is found by transforming the first
!        guess to grid points. This information is then used to interpolate
!        the forecast errors in the vertical to the model levels. Errors
!        for specific humidity are calculated assuming a simple error in
!        relative humidity.

!     Fields, as input, are assumed to occur in the following order:
!     1 u field errors,
!     2 v field errors,
!     3 h field errors.
!     The same ordering is maintained for the interpolated fields.
!     Additional derived fields are added:
!     4 Ps field errors,
!     5 q field errors.

!     Externals.
!     ----------   SUSPEC   - Read in the first guess
!                  SPEREESM - Direct spectral to grid-point transform
!                  SUINFCE  - Read the forecast errors, interpolate to the
!                             model grid.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley                       *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-09
!        Modified : 91-09-25 Bill Heckley ECMWF - Preparation for IO scheme
!                                                 Filtering of sigma fields
!        Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                            Use of MIOLIB for IO on forecast error files
!        Modified : 92-10-05 Bill Heckley - more 'realistic' specification
!                                           of relative humidity errors.
!        Modified : 93-10-27 Roberto Buizza - for conf 601
!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC
!        Modified : 95-11-30 Per Unden - Get surface fields for hum error
!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC
!        Modified : 95-12-22 M.Hamrud    Change of ZFIELD layout
!        M. Hamrud  :  95-10-30 - Removed CLCONF
!        M. Hamrud  :  95-12-15 - Removed call to SUFLFCE
!        M. Fisher  :  96-04-17 - Moved lots of code into SUINFCE
!        J.N.Thepaut :  96-11-12 - Read SP7OR and fill SPOR afterwards.
!        E. Holm    :  97-11-28 - Call to SUSPEC changed (incl. ozone) 
!        L. Dragulanescu :  97 MAY - ALADIN 3DVAR
!        R. El Khatib : 98-04-02 - Cleanup ALADIN 3DVAR
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      REAL ZFIELD(NBDYSZ)

      INTERFACE
#include "suspec.h"
#include "sugridf.h"
      END INTERFACE

!     ------------------------------------------------------------------
      NSTEP=-999
      NSPLI=-999

!*       1.    Initialize the first guess.
!              --------------------------------

!*    1.1   Read in the first guess

      LLFIRST=.TRUE.
      IF(NCONF.EQ.131 .AND. .NOT.LARCHFP) THEN
        CALL SWAP73
        CALL UPSPEC
        IF(LELAM) THEN
          CALL ESPNORMSM(0)
        ELSE
          CALL SPNORM(0)
        ENDIF
        CALL SWAP73
      ELSE
        LLINOR=.TRUE.
        CALL SUSPEC(LLFIRST,2,SP7VOR,SP7DIV,SP7T,SP7Q,SP7O3,SP7W,
     &              SP7S,SP7SPD,SP7SVD,SP7SV,SP7SP,SP7OR,SP7UB,
     &              SP7VB,LLINOR,LLSPOR)

!*    1.2   Ensure spor to be correct.

        DO J=1,NSPEC2
          SPOR(J)=SP7OR(J)
        ENDDO
      ENDIF


!*    2.    Initialize the background field

      IF(LFGNMI) THEN


        WRITE(NULOUT,'('' ********************************** '')')
        WRITE(NULOUT,'('' *                                * '')')
        WRITE(NULOUT,'('' *  INITIALIZING BACKGROUND FIELD * '')')
        WRITE(NULOUT,'('' *                                * '')')
        WRITE(NULOUT,'('' ********************************** '')')

        CALL SWAP73

        ITNMI=NITNMI
        NITNMI=2
        CALL CNMI
        NITNMI=ITNMI

        CALL SWAP73

      ENDIF

!*    2.1   Transform the first guess surface pressure (SP7) from
!*          spherical harmonics to grid-point space

      IF(LELAM) THEN
        CALL ESPEREESM(1,1,SP7SP,ZFIELD)
      ELSE
        CALL SPEREESM(1,1,SP7SP,ZFIELD)
      ENDIF

!*    2.2   Initialise surface fields for use in SUSHFCE

      CALL SUGRIDF(LLFIRST,1,SPOR,LLINOR,LLSPOR)

!     ------------------------------------------------------------------

!*    3.    Initialize Forecast error variances.
!           ------------------------------------

      IF (.NOT.LJBENER.AND..NOT.LELAM) THEN
        CALL SUINFCE (ZFIELD)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUECGES
