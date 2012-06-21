      SUBROUTINE UPSPEC

!**** *UPSPEC*  - Updates spectral arrays (NCONF=131).

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *UPSPEC

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-25 (Merry Christmas !!)
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-10-30 M.Hamrud - Removed CLCONF
!        Modified : 96-01-29 M.Fisher - Allow NTLPEC2.ne.NSPEC2
!     J-N Thepaut : 95-08-29 (update spectral array via fullpos)
!     E Andersson : 96-04-29 LARCHFP for ECMWF use
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV    ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NSTART   ,LOBSC1
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMNMIA  , ONLY : NITNMI
      USE YOMVAR   , ONLY : NUPTRA
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,
     &            SPW      ,SPS      ,SPSPD    ,SPSVD    ,SPSV     ,
     &            SPSP     ,SPOR
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMRINC  , ONLY : NTLPEC2

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "suspec.h"
      END INTERFACE  

      REAL :: ZSPUB(1:NFLEV), ZSPVB(1:NFLEV)

!      -----------------------------------------------------------

!*       1.    Read/write spectral arrays from previous variational file.
!              ----------------------------------------------------------

      IF(.NOT.LARCHFP.OR.(LOBSC1.AND.NUPTRA.GT.0)) THEN
        IF(NTLPEC2.GT.NSPEC2) THEN
          WRITE(NULOUT,*) 
     &      ' UPSPEC WARNING: RESOLUTIONS OF TRAJ. AND VAR. JOB DIFFER'
        ENDIF
      ENDIF

      NSTEP=NSTART-NITNMI
      IF(LOBSC1) THEN
        IF(NUPTRA.GT.0) THEN
          CALL STEPO('B00000000')
        ELSE
          IF(LARCHFP) THEN
!           If ECMWF Do nothing! Change of resolution is done externally.
            IF(.NOT. LECMWF) THEN
              CALL ARCHFP
            ENDIF
          ELSE
            CALL STEPO('T00000000')
          ENDIF
        ENDIF
      ELSE
        IF(LARCHFP) THEN
          LLINOR=.TRUE.
          LLSPOR=.FALSE.
          CALL SUSPEC(LLFIRST,1,SPVOR,SPDIV,SPT,SPQ,SPW,SPS,SPSV,SPSP,
     &                SPOR,SPSPD,SPSVD,ZSPUB,ZSPVB,LLINOR,LLSPOR)
        ELSE
          CALL STEPO('B00000000')
        ENDIF
      ENDIF

!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE UPSPEC
