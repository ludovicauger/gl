SUBROUTINE SUELLO

!**** *SUELLO * - Routine to allocate space for ALADIN variables

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUELLO*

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
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24

!     Modifications.
!     --------------
!      Modified : 01-03-14 M.Szczech Phasing ->AL15 ( + no more lmessp)
!      Modified : 01-03-15 M. Szczech allocate RDIO3E (ozone) for yomdim 
!      Modified : 02-04-09 A. Bogatchev cleaning of NFFTCR
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      A. Bogatchev : 03-04-16 Cleaning of NFPXLEV
!      C. Fischer:03-04-07 Modified dimensioning for nespzero (control_vector)
!      C. Fischer:03-09-30 moved spa1 from suello to sualspa
!      C. Moussy :03-10-15 removed NG3D3, NG2D3 
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!      K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LRUBC
USE YOMDIM   , ONLY : NMSMAX   ,NSMAX    ,NSPEC2G  
USE YEMDIM   , ONLY : NSECPLG
USE YEMDYN   , ONLY : XKCOEF  
USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,&
 & NCPLM    ,NCPL2N   ,NCPL4N   ,NCPLN    ,RLEPDIN  ,&
 & RLEPINN  ,RLEPDIM  ,RLEPINM  ,NESM0    ,&
 & NESM0G   ,NPME     ,NPNE     ,MVALUE   ,NESPZERO  

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUELLO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.1   LAPLACE SPACE ARRAYS - YEMLAP.

ALLOCATE(NCPL2M  (0:NMSMAX))
WRITE(NULOUT,9990) 'NCPL2M   ',SIZE(NCPL2M   ),SHAPE(NCPL2M   )
ALLOCATE(NCPL4M  (0:NMSMAX))
WRITE(NULOUT,9990) 'NCPL4M   ',SIZE(NCPL4M   ),SHAPE(NCPL4M   )
ALLOCATE(NCPLM  (0:NMSMAX))
WRITE(NULOUT,9990) 'NCPLM   ',SIZE(NCPLM   ),SHAPE(NCPLM   )
ALLOCATE(NCPL2N  (0:NSMAX))
WRITE(NULOUT,9990) 'NCPL2N   ',SIZE(NCPL2N   ),SHAPE(NCPL2N   )
ALLOCATE(NCPL4N  (0:NSMAX))
WRITE(NULOUT,9990) 'NCPL4N   ',SIZE(NCPL4N   ),SHAPE(NCPL4N   )
ALLOCATE(NCPLN  (0:NSMAX))
WRITE(NULOUT,9990) 'NCPLN   ',SIZE(NCPLN   ),SHAPE(NCPLN   )
ALLOCATE(RLEPDIN(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPDIN ',SIZE(RLEPDIN ),SHAPE(RLEPDIN )
ALLOCATE(RLEPINN(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPINN ',SIZE(RLEPINN ),SHAPE(RLEPINN )
ALLOCATE(RLEPDIM(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPDIM ',SIZE(RLEPDIM ),SHAPE(RLEPDIM )
ALLOCATE(RLEPINM(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPINM ',SIZE(RLEPINM ),SHAPE(RLEPINM )
ALLOCATE(NESM0  (0:NMSMAX ))
WRITE(NULOUT,9990) 'NESM0   ',SIZE(NESM0   ),SHAPE(NESM0   )
ALLOCATE(NESM0G (0:NMSMAX ))
WRITE(NULOUT,9990) 'NESM0G  ',SIZE(NESM0G  ),SHAPE(NESM0G  )
ALLOCATE(NESPZERO(1:2*(NSMAX+1)))
WRITE(NULOUT,9990) 'NESPZERO  ',SIZE(NESPZERO),SHAPE(NESPZERO)
ALLOCATE(NPME   (0:NMSMAX ))
WRITE(NULOUT,9990) 'NPME    ',SIZE(NPME    ),SHAPE(NPME    )
ALLOCATE(NPNE   (0:NSMAX ))
WRITE(NULOUT,9990) 'NPNE    ',SIZE(NPNE    ),SHAPE(NPNE    )
ALLOCATE(MVALUE   (NSPEC2G))
WRITE(NULOUT,9990) 'MVALUE    ',SIZE(MVALUE    ),SHAPE(MVALUE    )

!*       1.2   DYNAMICS - YEMDYN

IF(LRUBC) THEN
  ALLOCATE(XKCOEF (NSECPLG))
  WRITE(NULOUT,9990) 'XKCOEF   ',SIZE(XKCOEF   ),SHAPE(XKCOEF   )
ENDIF

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('SUELLO',1,ZHOOK_HANDLE)
END SUBROUTINE SUELLO
