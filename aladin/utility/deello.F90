SUBROUTINE DEELLO

#ifdef DOC

!**** *DEELLO * - Routine to deallocate space for variables in Aladin

!     Purpose.
!     --------
!           Deallocate space used in aladin.

!**   Interface.
!     ----------
!        *CALL* *DEELLO*

!     Explicit arguments :  None
!     --------------------
!        Called by FREEMEM

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------
!        Extraction from SUELLO and others
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-09
!        Modified : 98-11-21 R. El Khatib remove NCPL2MG, NCPL4MG ;
!        Modified : 98-04-01 R. El Khatib remove YEMFPSP
!        Modified : 98-12-11 C.Fischer deallocate NESPZERO
!        Modified : 99-03-30 R. El Khatib SP3UBC
!        Modified : 98-12-11 H.HADDOUCH deallocate NTSTAGP
!        Modified : 00-02-24 C.Fischer deallocate GVARGP (e131),SP7A1 (e801)
!        Modified : 00-04-05 C.Soci deallocate GT3GRD
!        Modified : 01-03-15 M. Szczech deallocate RDIO3E
!        Modified : 02-09-04 C. Moussy  deallocate EALFAL, EALFAM
!        Modified : 03-04-04 P.Termonia deallocate for Radnoti's new cpl design
!        Modified : 03-04-07 C. Fischer implement control_vector type
!        Modified : 03-09-30 C. Fischer remove spa1t,spa1,sp5a1,sp7a1
!        Modified : 03-10-02 C. Moussy remove GT3BUF, GT3GRD, intorduce GMVCPL.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!        Modified : 04-07-06 K. Yessad  Deallocation of GPNHBUF moved in DEALLO
!        R. El Khatib : 04-08-05 use YEMDIM
!        Modified : Nov-2004 F. Vana Deallocation of RDSVDE + cleaning.
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YEMDIM   , ONLY : NISNAX   ,NISMAX
USE YEMDYN   , ONLY : XKCOEF   ,RDIVORE  ,RDIDIVE  ,RDITE    ,&
 & RDIPDE   ,RDIVDE   ,RDIGFLE  ,RDISPE   ,RDSVORE  ,RDSDIVE ,RDSVDE
USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,NCPLM    ,NCPL2N   ,&
 & NCPL4N   ,NCPLN    ,RLEPDIN  ,RLEPINN  ,RLEPDIM  ,RLEPINM  ,&
 & NESM0    ,NESRN    ,NPME     ,NPNE     ,NESM0G   ,MVALUE   ,NESPZERO  
USE YEMSPBC  , ONLY : SPEVELT9 ,SPEVELT0
USE YEMGT3B  , ONLY : NLATGPP,NLONGPP,NLATGT3,NLONGT3,&
 & EALFAGT3,GMGT3,&
 & SP3UBC,GMVCPL,GFLCPL, GMVSCPL  
USE YEMBICU  , ONLY : EALFA    ,REPA     ,NFALFA   ,NEAL     ,NNAL     ,NMAL,&
 & EALFAL, EALFAM  
USE YOMCVA   , ONLY : YVAZX     ,YVAZG
USE YOMGEM   , ONLY : NESTAGP  ,NTSTAGP
USE YEMVARGP , ONLY : GVARGP
USE CONTROL_VECTORS

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEELLO',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*        1.    DEALLOCATE GENERAL VARIABLES
!               ----------------------------

IF (ALLOCATED(NISNAX )) DEALLOCATE(NISNAX )
IF (ALLOCATED(NISMAX )) DEALLOCATE(NISMAX )
IF (ALLOCATED(NESTAGP)) DEALLOCATE(NESTAGP)
IF (ALLOCATED(NTSTAGP)) DEALLOCATE(NTSTAGP)
IF (ALLOCATED(NCPL2M))  DEALLOCATE(NCPL2M )
IF (ALLOCATED(NCPL4M )) DEALLOCATE(NCPL4M )
IF (ALLOCATED(NCPLM  )) DEALLOCATE(NCPLM  )
IF (ALLOCATED(NCPL2N )) DEALLOCATE(NCPL2N )
IF (ALLOCATED(NCPL4N )) DEALLOCATE(NCPL4N )
IF (ALLOCATED(NCPLN  )) DEALLOCATE(NCPLN  )
IF (ALLOCATED(RLEPDIN)) DEALLOCATE(RLEPDIN)
IF (ALLOCATED(RLEPINN)) DEALLOCATE(RLEPINN)
IF (ALLOCATED(RLEPDIM)) DEALLOCATE(RLEPDIM)
IF (ALLOCATED(RLEPINM)) DEALLOCATE(RLEPINM)
IF (ALLOCATED(NESM0  )) DEALLOCATE(NESM0  )
IF (ALLOCATED(NESM0G )) DEALLOCATE(NESM0G )
IF (ALLOCATED(NESRN  )) DEALLOCATE(NESRN  )
IF (ALLOCATED(NESPZERO)) DEALLOCATE(NESPZERO)
IF (ALLOCATED(NPME   )) DEALLOCATE(NPME   )
IF (ALLOCATED(NPNE   )) DEALLOCATE(NPNE   )
IF (ALLOCATED(MVALUE )) DEALLOCATE(MVALUE )
IF (ALLOCATED(RDIVORE)) DEALLOCATE(RDIVORE)
IF (ALLOCATED(RDIDIVE)) DEALLOCATE(RDIDIVE)
IF (ALLOCATED(RDITE  )) DEALLOCATE(RDITE  )
IF (ALLOCATED(RDIPDE )) DEALLOCATE(RDIPDE )
IF (ALLOCATED(RDIVDE )) DEALLOCATE(RDIVDE )
IF (ALLOCATED(RDISPE )) DEALLOCATE(RDISPE )
IF (ALLOCATED(RDIGFLE )) DEALLOCATE(RDIGFLE )
IF (ALLOCATED(RDSVORE)) DEALLOCATE(RDSVORE)
IF (ALLOCATED(RDSDIVE)) DEALLOCATE(RDSDIVE)
IF (ALLOCATED(RDSVDE)) DEALLOCATE(RDSVDE)
IF (ALLOCATED(EALFA))   DEALLOCATE(EALFA)
IF (ALLOCATED(EALFAL))  DEALLOCATE(EALFAL)
IF (ALLOCATED(EALFAM))  DEALLOCATE(EALFAM)
IF (ALLOCATED(NFALFA))  DEALLOCATE(NFALFA)
IF (ALLOCATED(NEAL   )) DEALLOCATE(NEAL   )
IF (ALLOCATED(NNAL   )) DEALLOCATE(NNAL   )
IF (ALLOCATED(NMAL   )) DEALLOCATE(NMAL   )
IF (ALLOCATED(REPA   )) DEALLOCATE(REPA   )
IF (ALLOCATED(XKCOEF )) DEALLOCATE(XKCOEF )
IF (ALLOCATED(SPEVELT9)) DEALLOCATE(SPEVELT9)
IF (ALLOCATED(SPEVELT0)) DEALLOCATE(SPEVELT0)
IF (ALLOCATED(SP3UBC)) DEALLOCATE(SP3UBC)
IF (ALLOCATED(GMVCPL)) DEALLOCATE(GMVCPL)
IF (ALLOCATED(GMVSCPL)) DEALLOCATE(GMVSCPL)
IF (ALLOCATED(GFLCPL)) DEALLOCATE(GFLCPL)
IF (ALLOCATED(NLATGPP)) DEALLOCATE(NLATGPP)
IF (ALLOCATED(NLONGPP)) DEALLOCATE(NLONGPP)
IF (ALLOCATED(NLATGT3)) DEALLOCATE(NLATGT3)
IF (ALLOCATED(NLONGT3)) DEALLOCATE(NLONGT3)
IF (ALLOCATED(EALFAGT3)) DEALLOCATE(EALFAGT3)
IF (ALLOCATED(GMGT3)) DEALLOCATE(GMGT3)

!*        2.    DEALLOCATE SPACE FOR CONTROL VARIABLE
!               -------------------------------------

IF (YVAZX%lalloc ) CALL DEALLOCATE_CTLVEC(YVAZX)
IF (YVAZG%lalloc ) CALL DEALLOCATE_CTLVEC(YVAZG)

!*        3.    DEALLOCATE ADDITIONNAL VARIABLES FOR TRAJECTORY
!               -----------------------------------------------

! moved to dealspa

!*        4.    DEALLOCATE GRIDPOINT BUFFERS
!               ----------------------------

IF (ALLOCATED(GVARGP )) DEALLOCATE(GVARGP)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEELLO',1,ZHOOK_HANDLE)
END SUBROUTINE DEELLO
