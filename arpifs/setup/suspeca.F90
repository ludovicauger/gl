SUBROUTINE SUSPECA(YDGEOMETRY,YDGFL,YDGFL5,KFILE, LDATA, PSPVOR, PSPDIV, PSPT, PSPGFL, PSPSP,&
                  & PSPOR, PSPSPD, PSPSVD, PSPUB, PSPVB, LDINOR)  

!**** *SUSPECA*  - Initialize the spectral fields from FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Initialize the spectral fields of the model from ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *SUSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read  (I)
!        LDATA : .TRUE. if data is returned from file                (O)
!        PSPVOR etc. - spectral fields                               (O)
!        LDINOR - switch for initializing the orography              (I)

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        see calls below.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      Ryad El Khatib *METEO-FRANCE*
!      Original     : 99-04-23 (replacement of suspecasm/dm)

!     Modifications.
!     --------------
!      R. El Khatib : 03-08-05 gfl
!      R. El Khatib : 03-04-17 Cleanups
!      R. El Khatib : 03-05-14 New interfaces euvgeovd
!      G. Hello     : supress the call to gnhpdvdconv at this level
!      M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!      M.Hamrud     : 10-Jan-2004 CY28R1 Cleaning
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!      R. Brozkova  :  05-07-23 Handle the divergence "X" term not to be read
!      R. El Ouaraini & R. El Khatib : 05-07-28 : New fields for the monitoring
!                     of update frequency of the coupling files for Aladin
!      Y. Bouteloup : 05-10-18 YCVGQ not read even it is spectral
!      K. Yessad    : 28 Feb 2006: cleanings (useless dummies, indentations).
!      Y. Seity     : 23-06 2006: remove YCVGQ specificities and replace by more
!                     general tests on NREQIN
!      R. El Khatib : 30-Mar-2010 reduce overhead of call to spreord
!      P.Marguinaud : 28-05-2010 Change SUMPIOH interface
!      R. El Khatib : 10-Aug-2011 NIOLEVG management
!      R. El Khatib : 01-Feb-2012 Extend I/O processors up to NPRTRV*NSTRIN
!      P.Marguinaud : 26-Apr-2012 Refactor using IOSPECA_MOD + fix bug in PSPGFL
!                                 initialization
!      P.Marguinaud : 11-Sep-2012 Refactor using IOFLDDESC_MOD, add call to SUSPECA_GP
!      P.Marguinaud : 10-Oct-2013 Use DIST_SPEC & EDIST_SPEC
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      P.Marguinaud : 10-Oct-2014 Read spectral fields using the IO server and use RDFA2SP
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : N3DINI, LSUSPECA_GP
USE YOMMP0   , ONLY : NPRTRV, MYSETV
USE IOSPECA_MOD, ONLY : IOSPECA_COUNT,&
                      & IOSPECA_CTX,&
                      & NSPECACT_READ,&
                      & IOSPECA_START,&
                      & IOSPECA_FINISH,&
                      & IOSPECA_SELECTD,&
                      & IOSPECA_VSETOFF,&
                      & IOSPECA_SELECTF
USE ERLBC_MOD, ONLY : YSUSPCTX

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

!     -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
LOGICAL           ,INTENT(OUT)   :: LDATA 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPOR(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSVD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPUB(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVB(:) 
LOGICAL           ,INTENT(IN)    :: LDINOR 
!     -------------------------------------------------------------------------
!     IFLDSPG: total number of fields to read
!     IVSETOFF: V-set offset for re-ordered fields
!     ZSPBUFL: a chunk of of spectral buffer fields (local)
INTEGER (KIND=JPIM) :: IFLDSPG, IFLDSPS
INTEGER (KIND=JPIM) :: I3DINI
LOGICAL   :: LLINOR

INTEGER(KIND=JPIM) :: IVSETOFF (NPRTRV)
INTEGER(KIND=JPIM) :: IREP
TYPE (IOFLDDESC),    ALLOCATABLE :: YLFLDSC (:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZSPBUFL (:,:)
TYPE (IOSPECA_CTX) :: YLIOSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "suspeca_gp.intfb.h"
#include "suspeca_fixup.intfb.h"
#include "rdfa2sp.intfb.h"
#include "suspeca_map_part2.intfb.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPECA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NRESOL=>YDDIM%NRESOL, NSEFRE=>YDDIM%NSEFRE, NSPEC2=>YDDIM%NSPEC2, &
 & NSPEC2G=>YDDIM%NSPEC2G)
!     -------------------------------------------------------------------------

IF (LSUSPECA_GP) THEN
  
  CALL SUSPECA_GP(YDGEOMETRY,YDGFL,YDGFL5,KFILE, LDATA, PSPVOR, PSPDIV, PSPT, PSPGFL, PSPSP,&
                 & PSPOR, PSPSPD, PSPSVD, PSPUB, PSPVB, LDINOR)  

  IF (LHOOK) CALL DR_HOOK('SUSPECA',1,ZHOOK_HANDLE)
  RETURN

ENDIF

CALL SUSPECA_MAP_PART2(YDGEOMETRY,IREP, YSUSPCTX, PSPVOR, PSPDIV, PSPT, PSPGFL,&
                      & PSPSP, PSPOR, PSPSPD, PSPSVD, PSPUB, PSPVB)


IF (IREP == 0) THEN
  IF (LHOOK) CALL DR_HOOK('SUSPECA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

I3DINI=N3DINI
LLINOR=LDINOR

IF (KFILE == 4) THEN
  CALL ABOR1('SUSPECA : BLENDING REMOVED')
ELSE
  LDATA = .TRUE.
ENDIF

! Count fields
CALL IOSPECA_COUNT(YDGEOMETRY%YRDIMV,NSPECACT_READ, IFLDSPG, LDINOR=LLINOR, K3DINI=I3DINI)

IF (IFLDSPG > 0) THEN

  CALL IOSPECA_START(YDGEOMETRY,YDGFL,YDGFL5,NSPECACT_READ, YLIOSP)

  ! Setup various local variables related to file
  ALLOCATE (YLFLDSC (IFLDSPG))
  CALL IOSPECA_SELECTD(YDGEOMETRY,NSPECACT_READ, YLFLDSC, LDINOR=LLINOR, K3DINI=I3DINI)

  ! Setup chunks of fields
  CALL IOSPECA_VSETOFF (YLFLDSC%IVSET, KVSETOFF=IVSETOFF)

  IFLDSPS = COUNT (YLFLDSC%IVSET == MYSETV)


  ALLOCATE (ZSPBUFL (NSPEC2, IFLDSPS))
  CALL RDFA2SP(YDGEOMETRY,IFLDSPG, IFLDSPS, ZSPBUFL, YLFLDSC, KFILE)

  CALL IOSPECA_SELECTF(YDGEOMETRY,NSPECACT_READ, YLIOSP, IFLDSPS, IVSETOFF(MYSETV), 0, YLFLDSC, ZSPBUFL,&
                      & PSPVOR=PSPVOR, PSPDIV=PSPDIV, PSPT=PSPT,     PSPGFL=PSPGFL,&
                      & PSPSP=PSPSP,   PSPOR=PSPOR,   PSPSPD=PSPSPD, PSPSVD=PSPSVD)

  DEALLOCATE (ZSPBUFL)

! Compute Vorticity, Divergence & mean wind from geographical wind

  CALL IOSPECA_FINISH(YDGEOMETRY,NSPECACT_READ, YLIOSP,&
                     & PSPVOR=PSPVOR, PSPDIV=PSPDIV,&
                     & PSPUB=PSPUB, PSPVB=PSPVB)

! Release descriptors

  DEALLOCATE (YLFLDSC)

  CALL SUSPECA_FIXUP(YDGEOMETRY,KFILE, PSPGFL, PSPSP)

ENDIF ! (IFLDSPG > 0)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPECA',1,ZHOOK_HANDLE)


END SUBROUTINE SUSPECA

