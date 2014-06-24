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
USE YOMDYNA  , ONLY : LSLHD_W  ,LSLHD_SVD
USE YEMDIM   , ONLY : YREDIM
USE YEMDYN   , ONLY : YREDYN
USE YOMDYN   , ONLY : YRDYN
USE YOM_YGFL , ONLY : YGFL
USE YOMGEM   , ONLY : YRGEM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

ASSOCIATE( &
 & SLHDA=>YRDYN%SLHDA, SLHDD0=>YRDYN%SLHDD0, SIHEG=>YRDYN%SIHEG, &
 & SIHEG2=>YRDYN%SIHEG2, SIHEGB=>YRDYN%SIHEGB, SIHEGB2=>YRDYN%SIHEGB2, &
 & RDIVORE=>YREDYN%RDIVORE, RDIDIVE=>YREDYN%RDIDIVE, RDITE=>YREDYN%RDITE, &
 & RDIGFLE=>YREDYN%RDIGFLE, RDIPDE=>YREDYN%RDIPDE, RDIVDE=>YREDYN%RDIVDE, &
 & RDISPE=>YREDYN%RDISPE, RDSVORE=>YREDYN%RDSVORE, RDSDIVE=>YREDYN%RDSDIVE, &
 & RDSVDE=>YREDYN%RDSVDE, LESIDG=>YREDYN%LESIDG, &
 & NSECPLG=>YREDIM%NSECPLG, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NSMAX=>YRDIM%NSMAX, NSPEC=>YRDIM%NSPEC, &
 & NGPTOT=>YRGEM%NGPTOT)

IF (LHOOK) CALL DR_HOOK('SUELDYNB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

! * Semi-implicit scheme for ALADIN real map factor.
IF (LESIDG) THEN
  ALLOCATE(YRDYN%SIHEG(NFLEVG,NSPEC,3))
  WRITE(NULOUT,9990) 'SIHEG    ',SIZE(SIHEG),SHAPE(SIHEG)
  ALLOCATE(YRDYN%SIHEG2(NFLEVG,NSMAX+1,2:3))
  WRITE(NULOUT,9990) 'SIHEG2   ',SIZE(SIHEG2),SHAPE(SIHEG2)
  IF (LNHDYN) THEN
    ALLOCATE(YRDYN%SIHEGB(NFLEVG,NSPEC,3))
    WRITE(NULOUT,9990) 'SIHEGB   ',SIZE(SIHEGB),SHAPE(SIHEGB)
    ALLOCATE(YRDYN%SIHEGB2(NFLEVG,NSMAX+1,2:3))
    WRITE(NULOUT,9990) 'SIHEGB2  ',SIZE(SIHEGB2),SHAPE(SIHEGB2)
  ENDIF
ENDIF

ALLOCATE(YREDYN%RDIVORE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIVORE  ',SIZE(RDIVORE  ),SHAPE(RDIVORE  )
ALLOCATE(YREDYN%RDIDIVE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIDIVE  ',SIZE(RDIDIVE  ),SHAPE(RDIDIVE  )
ALLOCATE(YREDYN%RDITE  (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDITE    ',SIZE(RDITE    ),SHAPE(RDITE    )
ALLOCATE(YREDYN%RDIGFLE(NFLEVG,NSECPLG,YGFL%NUMSPFLDS))
WRITE(NULOUT,9990) 'RDIGFLE   ',SIZE(RDIGFLE),SHAPE(RDIGFLE)
IF(LNHDYN) THEN
  ALLOCATE(YREDYN%RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
  ALLOCATE(YREDYN%RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
ELSE
  ! ** ??? useless in this case ??? **
  ALLOCATE(YREDYN%RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
  ALLOCATE(YREDYN%RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
ENDIF
ALLOCATE(YREDYN%RDISPE (NSECPLG))
WRITE(NULOUT,9990) 'RDISPE   ',SIZE(RDISPE   ),SHAPE(RDISPE   )

IF (LSLHD_W) THEN
  ALLOCATE(YREDYN%RDSVORE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSVORE  ',SIZE(RDSVORE  ),SHAPE(RDSVORE  )
  ALLOCATE(YREDYN%RDSDIVE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSDIVE  ',SIZE(RDSDIVE  ),SHAPE(RDSDIVE  )
ENDIF
IF(LNHDYN.AND.LSLHD_SVD) THEN
  ALLOCATE(YREDYN%RDSVDE(NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDSVDE  ',SIZE(RDSVDE  ),SHAPE(RDSVDE  )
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

IF (LHOOK) CALL DR_HOOK('SUELDYNB',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUELDYNB
