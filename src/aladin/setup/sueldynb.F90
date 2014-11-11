SUBROUTINE SUELDYNB

!**** *SUELDYNB * - Routine to allocate space for ALADIN variables
!     Arrays allocated under SUEDYN after reading NAMDYN and NEMDYN.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUELDYNB*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP) after routine SUELLO.

!     Modifications.
!     --------------
!        Original : Dec 2003.
!        F. Vana  : Nov 2004 - new field RDSVDE to allocate
!        F. Vana  : Feb 2005 - split of LSLHD key
!        F. Vana 08-Jun-2006 : Two new arrays for SLHD
!        I. Santos, I. Martinez : Mar 2010 - New arrays for RTM variable map factor
!        B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LNHDYN
USE YOMDIM   , ONLY : NSPEC    ,NSMAX
USE YOMDIMV  , ONLY : NFLEVG
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_SVD
USE YEMDIM   , ONLY : NSECPLG
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIGFLE   ,RDIPDE   ,RDIVDE   ,RDISPE   ,RDSVORE  ,RDSDIVE  ,RDSVDE  ,&
 & LESIDG
USE YOMDYN   , ONLY : SLHDA    ,SLHDD0   ,SIHEG    ,&
 & SIHEG2    ,SIHEGB   ,SIHEGB2
USE YOMDYNDIFF , ONLY : LGRADSP
USE YOM_YGFL , ONLY : YGFL
USE YOMGEM   , ONLY : NGPTOT

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUELDYNB',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

! * Semi-implicit scheme for ALADIN real map factor.
IF (LESIDG) THEN
  ALLOCATE(SIHEG(NFLEVG,NSPEC,3))
  WRITE(NULOUT,9990) 'SIHEG    ',SIZE(SIHEG),SHAPE(SIHEG)
  ALLOCATE(SIHEG2(NFLEVG,NSMAX+1,2:3))
  WRITE(NULOUT,9990) 'SIHEG2   ',SIZE(SIHEG2),SHAPE(SIHEG2)
  IF (LNHDYN) THEN
    ALLOCATE(SIHEGB(NFLEVG,NSPEC,3))
    WRITE(NULOUT,9990) 'SIHEGB   ',SIZE(SIHEGB),SHAPE(SIHEGB)
    ALLOCATE(SIHEGB2(NFLEVG,NSMAX+1,2:3))
    WRITE(NULOUT,9990) 'SIHEGB2  ',SIZE(SIHEGB2),SHAPE(SIHEGB2)
  ENDIF
ENDIF

IF(LGRADSP) THEN
#ifdef FIXME
  ALLOCATE(REFILV(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'REFILV   ',SIZE(REFILV  ),SHAPE(REFILV  )
  ALLOCATE(REFILD(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'REFILD   ',SIZE(REFILD  ),SHAPE(REFILD  )
#endif FIXME
ENDIF
ALLOCATE(RDIVORE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIVORE  ',SIZE(RDIVORE  ),SHAPE(RDIVORE  )
ALLOCATE(RDIDIVE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIDIVE  ',SIZE(RDIDIVE  ),SHAPE(RDIDIVE  )
ALLOCATE(RDITE  (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDITE    ',SIZE(RDITE    ),SHAPE(RDITE    )
ALLOCATE(RDIGFLE(NFLEVG,NSECPLG,YGFL%NUMSPFLDS))
WRITE(NULOUT,9990) 'RDIGFLE   ',SIZE(RDIGFLE),SHAPE(RDIGFLE)
IF(LNHDYN) THEN
  ALLOCATE(RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
  ALLOCATE(RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
ELSE
  ! ** ??? useless in this case ??? **
  ALLOCATE(RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
  ALLOCATE(RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
ENDIF
ALLOCATE(RDISPE (NSECPLG))
WRITE(NULOUT,9990) 'RDISPE   ',SIZE(RDISPE   ),SHAPE(RDISPE   )

IF (LSLHD_W) THEN
  ALLOCATE(RDSVORE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSVORE  ',SIZE(RDSVORE  ),SHAPE(RDSVORE  )
  ALLOCATE(RDSDIVE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSDIVE  ',SIZE(RDSDIVE  ),SHAPE(RDSDIVE  )
ENDIF
IF(LNHDYN.AND.LSLHD_SVD) THEN
  ALLOCATE(RDSVDE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSVDE  ',SIZE(RDSVDE  ),SHAPE(RDSVDE  )
ENDIF

! * SLHD
! ky: for SLHD.. arrays it is recommended to allocate them even if LSLHD=F,
!     to avoid false alarms in "bound checking" runs,
!     because they are passed to SLag routines via dummy arg.
ALLOCATE(SLHDA(NGPTOT))
ALLOCATE(SLHDD0(NGPTOT))

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELDYNB',1,ZHOOK_HANDLE)
END SUBROUTINE SUELDYNB
