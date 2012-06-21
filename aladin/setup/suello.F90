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
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-24
!        V. Ducrocq (92-07-06) allocate memory for coupling variables
!        I. Ihasz   (92-11-12)
!        R. Bubnova (95-02-04) NH variables and cleaning
!        Modified : 95-05-31  F90-LD
!        Modified : 96-02-01  A. Horanyi NESM0 for the reordering of spectral
!                                        arrays
!        Modified : 96-06-03 L.D. : ->AL06
!        Modified : 97-06-20 P. Le Moigne : cleaning multitasking setup
!        Modified : 97-11-10 A. Horanyi: allocation of MVALUE array
!        Modified : 98-11-21 R. El Khatib remove NCPL2MG, NCPL4MG ;
!                      set NCPLM, NCPL2M, NCPL4M, NPME as global adresses
!        Modified : 98-04-01 R. El Khatib replace SPUFP, SPBFP by SPUB, SPVB
!        Modified : 98-12-11 C.Fischer allocate NESPZERO for yemecain
!        Modified : 01-03-14 M.Szczech Phasing ->AL15 ( + no more lmessp)
!        Modified : 01-03-15 M. Szczech allocate RDIO3E (ozone) for yomdim 
!        Modified : 02-04-09 A. Bogatchev cleaning of NFFTCR
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    A. Bogatchev : 03-04-16 Cleaning of NFPXLEV
!        C. Fischer:03-04-07 Modified dimensioning for nespzero (control_vector)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPRGPNS  ,LFPOS    ,LNHDYN   ,LRUBC
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,&
            &NFLEVG   ,NPROMA   ,NMSMAX   ,NSMAX    ,&
            &NSPEC2G
USE YEMDIM   , ONLY : NSECPLG  ,NG3D3    ,NG2D3    ,NGALFU   ,NGALEF
USE YEMDYN   , ONLY : SIEHEL   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
            &RDIQE    ,RDIO3E   ,RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE   ,&
            &XKCOEF
USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,&
            &NCPLM    ,NCPL2N   ,NCPL4N   ,NCPLN    ,RLEPDIN  ,&
            &RLEPINN  ,RLEPDIM  ,RLEPINM  ,NESM0    ,NESRN    ,&
            &NESM0G   ,NPME     ,NPNE     ,MVALUE   ,NESPZERO
USE YEMSP    , ONLY : SPA1     ,SPUB     ,SPVB
USE YEMBICU  , ONLY : REPA     ,NFALFA   ,NEAL     ,NNAL     ,NMAL


IMPLICIT NONE

!        LOCAL INTEGER SCALARS
INTEGER_M :: JL

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.2   LAPLACE SPACE ARRAYS - YEMLAP.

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
ALLOCATE(NESRN  (0:NSMAX ))
WRITE(NULOUT,9990) 'NESRN   ',SIZE(NESRN   ),SHAPE(NESRN   )
ALLOCATE(NESPZERO(1:2*(NSMAX+1)))
WRITE(NULOUT,9990) 'NESPZERO  ',SIZE(NESPZERO),SHAPE(NESPZERO)
ALLOCATE(NPME   (0:NMSMAX ))
WRITE(NULOUT,9990) 'NPME    ',SIZE(NPME    ),SHAPE(NPME    )
ALLOCATE(NPNE   (0:NSMAX ))
WRITE(NULOUT,9990) 'NPNE    ',SIZE(NPNE    ),SHAPE(NPNE    )
ALLOCATE(MVALUE   (NSPEC2G))
WRITE(NULOUT,9990) 'MVALUE    ',SIZE(MVALUE    ),SHAPE(MVALUE    )

!*       1.3   MEAN SPECTRAL ARRAYS - SPA1
ALLOCATE(SPA1(NFLEVG,2))
!$OMP PARALLEL DO PRIVATE(JL)
DO JL=1,NFLEVG
  SPA1(JL,1)=_ZERO_
  SPA1(JL,2)=_ZERO_
ENDDO
!$OMP END PARALLEL DO
WRITE(NULOUT,9990) 'SPA1     ',SIZE(SPA1     ),SHAPE(SPA1     )


!*       1.5   DYNAMICS - YEMDYN

ALLOCATE(SIEHEL(NFLEVG,NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'SIEHEL   ',SIZE(SIEHEL   ),SHAPE(SIEHEL   )
ALLOCATE(RDIVORE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIVORE  ',SIZE(RDIVORE  ),SHAPE(RDIVORE  )
ALLOCATE(RDIDIVE(NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIDIVE  ',SIZE(RDIDIVE  ),SHAPE(RDIDIVE  )
ALLOCATE(RDITE  (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDITE    ',SIZE(RDITE    ),SHAPE(RDITE    )
ALLOCATE(RDIQE  (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIQE    ',SIZE(RDIQE    ),SHAPE(RDIQE    )
ALLOCATE(RDIO3E (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDIO3E   ',SIZE(RDIO3E   ),SHAPE(RDIO3E   )
IF(LNHDYN) THEN
  ALLOCATE(RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
  ALLOCATE(RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
ELSE
  ALLOCATE(RDIPDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIPDE   ',SIZE(RDIPDE   ),SHAPE(RDIPDE   )
  ALLOCATE(RDIVDE (NFLEVG,NSECPLG))
  WRITE(NULOUT,9990) 'RDIVDE   ',SIZE(RDIVDE   ),SHAPE(RDIVDE   )
ENDIF
ALLOCATE(RDISVE (NFLEVG,NSECPLG))
WRITE(NULOUT,9990) 'RDISVE   ',SIZE(RDISVE   ),SHAPE(RDISVE   )
ALLOCATE(RDISPE (NSECPLG))
WRITE(NULOUT,9990) 'RDISPE   ',SIZE(RDISPE   ),SHAPE(RDISPE   )
IF(LRUBC) THEN
  ALLOCATE(XKCOEF (NSECPLG))
  WRITE(NULOUT,9990) 'XKCOEF   ',SIZE(XKCOEF   ),SHAPE(XKCOEF   )
ENDIF

!*       1.6   Relaxation - YEMBICU

ALLOCATE(NFALFA(NGALFU))
WRITE(NULOUT,9990) 'NFALFA   ',SIZE(NFALFA   ),SHAPE(NFALFA   )
ALLOCATE(NEAL   (NGALEF))
WRITE(NULOUT,9990) 'NEAL     ',SIZE(NEAL     ),SHAPE(NEAL     )
ALLOCATE(NNAL   (NGALEF))
WRITE(NULOUT,9990) 'NNAL     ',SIZE(NNAL     ),SHAPE(NNAL     )
ALLOCATE(NMAL   (NGALEF))
WRITE(NULOUT,9990) 'NMAL     ',SIZE(NMAL     ),SHAPE(NMAL     )
ALLOCATE(REPA   (NGALEF))
WRITE(NULOUT,9990) 'REPA     ',SIZE(REPA     ),SHAPE(REPA     )


!     ------------------------------------------------------------------

!*       2.    COMPUTES ABSOLUTE ADDRESS
!              --------------------------



!*       2.1   MEAN SPECTRAL ARRAYS


SPUB => SPA1(1:NFLEVG,1)
SPVB => SPA1(1:NFLEVG,2)

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUELLO
