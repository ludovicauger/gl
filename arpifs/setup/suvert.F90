#ifdef RS6K
! compiler bug on RS6000
@PROCESS NOOPTIMIZE
#endif
SUBROUTINE SUVERT(LDDO)

!**** *SUVERT*  - Routine to initialize vertical coordinate

!     Purpose.
!     --------
!           Initialize the hybrid-cordinate system of the model.

!**   Interface.
!     ----------

!     *CALL* SUVERT
!        Explicit arguments :
!        --------------------
!        LDDO : allows to activate or desactivate some parts of this routine.
!               (parts under LDDO are not done in the call to SUVERT done under SUVERTDLR).

!        Implicit arguments :
!        --------------------
!        see the modules used above.

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!       => new arrays VCUICOH and NVAUTH.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 04-11-15 by K. YESSAD: add printings for VAF and VBF.
!      15-Feb-2005 K. Yessad  add variable TOPPRES.
!      30-Jun-2008 J. Masek   Auxiliary quantities for SLHD interpolators.
!      15-Sep-2008 K. Yessad  LREGETA -> LREGETA+LVFE_REGETA.
!      31-Mar-2011 M.Hamrud Intruduce NAMVV0 to have the possibility to
!       force reading NAMVV1. This is because of issues with representing
!       the A and B in GRIB1 and GRIB2 (not bit-identicle)
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TVAB, TVETA, TVSLETA
!      R. El Khatib 10-Aug-2011 NIOLEVG management
!      K. Yessad (Mar 2012): code reorganisation
!      K. Yessad (Apr 2012): optimise calculation of NRLEVX.
!      K. Yessad (Jun 2012): externalisable SUVSLETA to compute YRVSLETA.
!      R. El Khatib 26-Jul-2012 part 1 moved in SUVV1
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NRLEVX   ,NIOLEVG
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPRINTLEV,LSLAG    ,LREGETA  ,LVFE_REGETA,LOUTPUT  ,LNHDYN
USE YOMGEM   , ONLY : YRVAB    ,YRVETA   
USE YOMVV1   , ONLY : DVALH    ,DVBH
USE YOMCVER  , ONLY : LVERTFE
USE YOMDYNA  , ONLY : LVSPLIP  ,LGWADV   ,LSLHD    ,LSLHDQUAD,SLHDEPSV
USE IOSTREAM_MIX , ONLY : INI_IOSTREAM

!-------------------------------------------------------------------------------

IMPLICIT NONE
LOGICAL,INTENT(IN) :: LDDO

!-------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZVALH(0:NIOLEVG), ZVBH(0:NIOLEVG)
REAL(KIND=JPRB) :: ZVBF(NFLEVG+1)
INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(ZVALH)

INTEGER(KIND=JPIM) :: IREF, JL, JLEV, JIT

REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZD5, ZD6, ZDVETAH, ZFAC  
LOGICAL :: LLNEED_VSPLIP,LLNEED_VCUICO,LLNEED_VCUICOH,LLNEED_NVAUTF,LLNEED_NVAUTH
LOGICAL :: LLNEED(5),LLVERBOSE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suvertfe.intfb.h"
#include "suvsleta.intfb.h"
#include "suvsplip.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*            2. SET UP VERTICAL SYSTEM: YRVETA and VFE OPERATORS.
!             ----------------------------------------------------

IF (NFLEVG > 1) THEN

  DO JLEV=0,NFLEVG
    IF (LREGETA) THEN
      YRVETA%VETAH(JLEV)=REAL(JLEV,JPRB)/REAL(NFLEVG,JPRB)
    ELSE
      YRVETA%VETAH(JLEV)=YRVAB%VALH(JLEV)+YRVAB%VBH(JLEV)
    ENDIF
    IF(JLEV > 0) YRVETA%VETAF(JLEV)=(YRVETA%VETAH(JLEV)+YRVETA%VETAH(JLEV-1))*0.5_JPRB
  ENDDO
  YRVETA%VETAF(0)=YRVETA%VETAH(0) ! equal to zero if the top pressure is zero.
  YRVETA%VETAF(NFLEVG+1)=YRVETA%VETAH(NFLEVG) ! equal to one.

  IF(LVERTFE) THEN
    IF(NIOLEVG /= NFLEVG) THEN
      CALL ABOR1('SUVERT: HANDLING NIOLEVG /= NFLEVG WITH LVERTFE IS NOT YET CODED')
    ENDIF 
    DO JLEV=0,NFLEVG
      IF (LVFE_REGETA) THEN
        YRVETA%VFE_ETAH(JLEV)=REAL(JLEV,JPRB)/REAL(NFLEVG,JPRB)
      ELSE
        YRVETA%VFE_ETAH(JLEV)=YRVAB%VALH(JLEV)+YRVAB%VBH(JLEV)
      ENDIF
      IF(JLEV > 0) YRVETA%VFE_ETAF(JLEV)=(YRVETA%VFE_ETAH(JLEV)+YRVETA%VFE_ETAH(JLEV-1))*0.5_JPRB
    ENDDO
    YRVETA%VFE_ETAF(0)=YRVETA%VFE_ETAH(0) ! equal to zero if the top pressure is zero.
    YRVETA%VFE_ETAF(NFLEVG+1)=YRVETA%VFE_ETAH(NFLEVG) ! equal to one.
    DO JLEV=1,NFLEVG
      YRVETA%VFE_RDETAH(JLEV)=1.0_JPRB/(YRVETA%VFE_ETAH(JLEV)-YRVETA%VFE_ETAH(JLEV-1))
    ENDDO

    ! * compute VFE operators (RDERI, RINTE, ...)
    CALL SUVERTFE
  ENDIF

  IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
    WRITE(NULOUT,*) ''
    WRITE(NULOUT,*) ' * ETA at half levels:'
    WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,5X,''     ETA            '')')
    DO JLEV=0,NFLEVG
      WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,(5X,F20.10))')JLEV,YRVETA%VETAH(JLEV)
    ENDDO
    IF (LVERTFE) THEN
      WRITE(NULOUT,*) ''
      WRITE(NULOUT,*) ' * VFE_ETA at half levels:'
      WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,5X,''     VFE_ETA        '')')
      DO JLEV=0,NFLEVG
        WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,(5X,F20.10))')JLEV,YRVETA%VFE_ETAH(JLEV)
      ENDDO
    ENDIF
  ENDIF

ELSE

  !*  Set-up vertical system for 2D models (coherence with SUOPH)
  YRVETA%VETAF(0)=0._JPRB
  YRVETA%VETAF(1)=0.5_JPRB
  YRVETA%VETAF(2)=1.0_JPRB
  DO JLEV=0,1
    YRVETA%VETAH(JLEV)=YRVAB%VALH(JLEV)+YRVAB%VBH(JLEV)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*            3. SET UP VERTICAL SYSTEM: YRVAB.
!             ---------------------------------

IF(NFLEVG > 1 .AND. LVERTFE) THEN

  DO JLEV=1,NFLEVG
    YRVAB%VDELB(JLEV)=YRVAB%VBH(JLEV)-YRVAB%VBH(JLEV-1)
    ZVBH(JLEV)=YRVAB%VDELB(JLEV)*YRVETA%VFE_RDETAH(JLEV)
    YRVAB%VDELA(JLEV)=YRVAB%VAH(JLEV)-YRVAB%VAH(JLEV-1)
  ENDDO

  CALL VERINT(1,1,1,NFLEVG,ZVBH(1),ZVBF,0)

  ! NORMALIZE VDELB
  DO JLEV=1,NFLEVG
    YRVAB%VDELB(JLEV)=YRVAB%VDELB(JLEV)/ZVBF(NFLEVG+1)
    ZVBH(JLEV)=YRVAB%VDELB(JLEV)*YRVETA%VFE_RDETAH(JLEV)
  ENDDO
  CALL VERINT(1,1,1,NFLEVG,ZVBH(1),ZVBF,0)
  DO JLEV=1,NFLEVG
    YRVAB%VBF(JLEV)=ZVBF(JLEV)
  ENDDO
  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) ' INTEGRAL OF VDELB=',ZVBF(NFLEVG+1)

  ! CHECK VDELA
  DO JIT=1,3
    DO JLEV=1,1
      ZVBH(JLEV)=YRVAB%VDELA(JLEV)*YRVETA%VFE_RDETAH(JLEV)
      IF(YRVAB%VDELA(JLEV) < 0.0_JPRB) IREF=JLEV
    ENDDO
    DO JLEV=2,NFLEVG
      ZVBH(JLEV)=YRVAB%VDELA(JLEV)*YRVETA%VFE_RDETAH(JLEV)
      IF(YRVAB%VDELA(JLEV) < 0.0_JPRB .AND. YRVAB%VDELA(JLEV-1) >= 0.0_JPRB) IREF=JLEV
    ENDDO
    CALL VERINT(1,1,1,NFLEVG,ZVBH(1),ZVBF,0)
    WRITE(NULOUT,*) ' ITERATION ',JIT,', INTEGRAL OF VDELA=',ZVBF(NFLEVG+1)
    ZFAC=ZVBF(IREF)/(ZVBF(IREF)-ZVBF(NFLEVG+1))
    DO JLEV=1,IREF
      YRVAB%VDELA(JLEV)=YRVAB%VDELA(JLEV)/ZFAC
      ZVBH(JLEV)=YRVAB%VDELA(JLEV)*YRVETA%VFE_RDETAH(JLEV)
    ENDDO
  ENDDO
  CALL VERINT(1,1,1,NFLEVG,ZVBH(1),ZVBF,0)
  WRITE(NULOUT,*) ' AFTER ADJUSTING, INTEGRAL OF VDELA=',ZVBF(NFLEVG+1)
  DO JLEV=1,NFLEVG
    YRVAB%VAF(JLEV)=ZVBF(JLEV)
  ENDDO

  DO JLEV=1,NFLEVG
    ZVBH(JLEV)=1.0_JPRB
  ENDDO
  CALL VERINT(1,1,1,NFLEVG,ZVBH(1),ZVALH,0)
  WRITE(NULOUT,*) ' INTEGRAL OF 1.=',ZVALH(NFLEVG)

  DO JLEV=1,NFLEVG
    YRVAB%VC(JLEV)=YRVAB%VAH(JLEV)*YRVAB%VBH(JLEV-1)-YRVAB%VAH(JLEV-1)*YRVAB%VBH(JLEV)
  ENDDO

ELSEIF (NFLEVG > 1 .AND. .NOT.LVERTFE) THEN

  ! attributes VDELA, VAF, VBF are not used in this case.
  DO JLEV=1,NFLEVG
    YRVAB%VC(JLEV)=YRVAB%VAH(JLEV)*YRVAB%VBH(JLEV-1)-YRVAB%VAH(JLEV-1)*YRVAB%VBH(JLEV)
    YRVAB%VDELB(JLEV)=YRVAB%VBH(JLEV)-YRVAB%VBH(JLEV-1)
  ENDDO

ELSE

  !*  Set-up vertical system for 2D models (coherence with SUOPH)
  ! attributes VC, VDELA, VDELB, VAF, VBF are not used in this case.
  YRVAB%VAH(0)=0._JPRB
  YRVAB%VAH(1)=0._JPRB
  YRVAB%VALH(0)=0._JPRB
  YRVAB%VALH(1)=0._JPRB
  YRVAB%VBH (0)=0._JPRB
  YRVAB%VBH (1)=1._JPRB

ENDIF

IF (LOUTPUT) THEN

  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) ' * A and B at half levels:'
  WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,&
   & 5X,''     ALPHA          '',&
   & 5X,''     B              '',&
   & 5X,''     A              '')')  

  DO JLEV=0,NFLEVG
    WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,3(5X,F20.10))')&
     & JLEV,YRVAB%VALH(JLEV),YRVAB%VBH(JLEV),YRVAB%VAH(JLEV)  
  ENDDO

  IF (LVERTFE) THEN
    WRITE(NULOUT,*) ''
    WRITE(NULOUT,*) ' * A and B at full levels:'
    WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,&
     & 5X,''     B              '',&
     & 5X,''     A              '')')  

    DO JLEV=1,NFLEVG
      WRITE(UNIT=NULOUT,FMT='(1X,I3,2X,2(5X,F20.10))')&
       & JLEV,YRVAB%VBF(JLEV),YRVAB%VAF(JLEV)  
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*            4. SET UP VERTICAL SYSTEM: YRVSLETA.
!             ------------------------------------

! values of these keys must be updated according to the current use of vertical interpolations.
LLNEED_VSPLIP=LSLAG.AND.LVSPLIP            ! spline vertical interpolations
LLNEED_VCUICO=LSLAG                        ! cubic interpolations for full level quantities
LLNEED_VCUICOH=LSLAG.AND.LNHDYN.AND.LGWADV ! cubic interpolations for half level quantities
LLNEED_NVAUTF=LSLAG                        ! any vertical interpolation for full level quantities
LLNEED_NVAUTH=LSLAG.AND.LNHDYN.AND.LGWADV  ! any vertical interpolation for half level quantities

IF (NFLEVG > 1) THEN

  ! * compute optimal value of NRLEVX; set to (2 / min(delta eta)) + 1
  IF (LLNEED_NVAUTF .OR. LLNEED_NVAUTH) THEN
    ZDVETAH=1._JPRB
    DO JLEV=1,NFLEVG
      ZDVETAH=MIN(ZDVETAH,YRVETA%VETAH(JLEV)-YRVETA%VETAH(JLEV-1))
    ENDDO
    NRLEVX=NINT(2.0_JPRB/ZDVETAH + 0.5_JPRB)+1
  ELSE
    NRLEVX=1
  ENDIF
  WRITE(NULOUT,*) ''
  WRITE(NULOUT,*) ' NRLEVX=',NRLEVX

  ! * externalisable part of interpolator: computes RVSPTRI, RVSPC, RFVV.
  IF (LLNEED_VSPLIP) THEN 
    CALL SUVSPLIP
  ENDIF

  ! * externalisable part of interpolator: attributes of YRVSLETA.
  LLNEED(1)=LLNEED_VCUICO
  LLNEED(2)=LLNEED_VCUICOH
  LLNEED(3)=LLNEED_NVAUTF
  LLNEED(4)=LLNEED_NVAUTH
  LLNEED(5)=LLNEED_VSPLIP
  LLVERBOSE=LOUTPUT.AND.NPRINTLEV >= 1
  CALL SUVSLETA(LLNEED,LLVERBOSE)

ELSE

  NRLEVX=1

ENDIF ! NFLEVG

!     ------------------------------------------------------------------

!*            5. ADDITIONAL ACTIONS.
!             ----------------------

IF (LDDO) THEN
  IF (NIOLEVG == NFLEVG) THEN
    CALL INI_IOSTREAM(PVAH=YRVAB%VAH(:),PVBH=YRVAB%VBH(:))
  ELSE
    ! This case is general ; but the case above is kept for safety
    DO JLEV=0,NIOLEVG
      ZVALH(JLEV)=REAL(DVALH(JLEV),JPKS)/YRVAB%VP00
      ZVBH (JLEV)=REAL(DVBH(JLEV),JPKS)
    ENDDO
    CALL INI_IOSTREAM(KFLEVG=NIOLEVG,PVAH=ZVALH,PVBH=ZVBH)
  ENDIF
ENDIF ! LDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERT',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERT
