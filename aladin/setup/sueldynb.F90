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
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_SVD ,LGRADSP
USE YEMDIM   , ONLY : YREDIM
USE YEMDYN   , ONLY : YREDYN
USE YOMDYN   , ONLY : YRDYN
USE YOM_YGFL , ONLY : YGFL
USE YOMGEM   , ONLY : YRGEM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUELDYNB',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & LESIDG=>YREDYN%LESIDG, &
 & NSECPLG=>YREDIM%NSECPLG, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NSMAX=>YRDIM%NSMAX, NSPEC=>YRDIM%NSPEC, &
 & NGPTOT=>YRGEM%NGPTOT)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

! * Semi-implicit scheme for ALADIN real map factor.
IF (LESIDG) THEN
  ALLOCATE(YRDYN%SIHEG(NFLEVG,NSPEC,3))
  WRITE(NULOUT,9990) 'SIHEG    ',SIZE(YRDYN%SIHEG),SHAPE(YRDYN%SIHEG)
  ALLOCATE(YRDYN%SIHEG2(NFLEVG,NSMAX+1,2:3))
  WRITE(NULOUT,9990) 'SIHEG2   ',SIZE(YRDYN%SIHEG2),SHAPE(YRDYN%SIHEG2)
  IF (LNHDYN) THEN
    ALLOCATE(YRDYN%SIHEGB(NFLEVG,NSPEC,3))
    WRITE(NULOUT,9990) 'SIHEGB   ',SIZE(YRDYN%SIHEGB),SHAPE(YRDYN%SIHEGB)
    ALLOCATE(YRDYN%SIHEGB2(NFLEVG,NSMAX+1,2:3))
    WRITE(NULOUT,9990) 'SIHEGB2  ',SIZE(YRDYN%SIHEGB2),SHAPE(YRDYN%SIHEGB2)
  ENDIF
ENDIF

IF(LGRADSP) THEN
  ALLOCATE(YREDYN%REFILV(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'REFILV   ',SIZE(YREDYN%REFILV  ),SHAPE(YREDYN%REFILV  )
  ALLOCATE(YREDYN%REFILD(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'REFILD   ',SIZE(REFILD  ),SHAPE(REFILD  )
ENDIF
ALLOCATE(YREDYN%RDIVORE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIVORE  ',SIZE(YREDYN%RDIVORE  ),SHAPE(YREDYN%RDIVORE  )
ALLOCATE(YREDYN%RDIDIVE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIDIVE  ',SIZE(YREDYN%RDIDIVE  ),SHAPE(YREDYN%RDIDIVE  )
ALLOCATE(YREDYN%RDITE  (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDITE    ',SIZE(YREDYN%RDITE    ),SHAPE(YREDYN%RDITE    )
ALLOCATE(YREDYN%RDIGFLE(NFLEVG,NSECPLG,YGFL%NUMSPFLDS))
WRITE(NULOUT,9990) 'RDIGFLE   ',SIZE(YREDYN%RDIGFLE),SHAPE(YREDYN%RDIGFLE)
IF(LNHDYN) THEN
  ALLOCATE(YREDYN%RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(YREDYN%RDIPDE   ),SHAPE(YREDYN%RDIPDE   )
  ALLOCATE(YREDYN%RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(YREDYN%RDIVDE   ),SHAPE(YREDYN%RDIVDE   )
ELSE
  ! ** ??? useless in this case ??? **
  ALLOCATE(YREDYN%RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(YREDYN%RDIPDE   ),SHAPE(YREDYN%RDIPDE   )
  ALLOCATE(YREDYN%RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(YREDYN%RDIVDE   ),SHAPE(YREDYN%RDIVDE   )
ENDIF
ALLOCATE(YREDYN%RDISPE (NSECPLG))
WRITE(NULOUT,9990) 'RDISPE   ',SIZE(YREDYN%RDISPE   ),SHAPE(YREDYN%RDISPE   )

IF (LSLHD_W) THEN
  ALLOCATE(YREDYN%RDSVORE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSVORE  ',SIZE(YREDYN%RDSVORE  ),SHAPE(YREDYN%RDSVORE  )
  ALLOCATE(YREDYN%RDSDIVE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSDIVE  ',SIZE(YREDYN%RDSDIVE  ),SHAPE(YREDYN%RDSDIVE  )
ENDIF
IF(LNHDYN.AND.LSLHD_SVD) THEN
  ALLOCATE(YREDYN%RDSVDE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSVDE  ',SIZE(YREDYN%RDSVDE  ),SHAPE(YREDYN%RDSVDE  )
ENDIF

! * SLHD
! ky: for SLHD.. arrays it is recommended to allocate them even if LSLHD=F,
!     to avoid false alarms in "bound checking" runs,
!     because they are passed to SLag routines via dummy arg.
ALLOCATE(YRDYN%SLHDA(NGPTOT))
ALLOCATE(YRDYN%SLHDD0(NGPTOT))

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUELDYNB',1,ZHOOK_HANDLE)
END SUBROUTINE SUELDYNB
