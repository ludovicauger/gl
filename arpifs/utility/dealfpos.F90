SUBROUTINE DEALFPOS

!**** *DEALFPOS* - Deallocate the working arrays for Full-POS computation.

!     Purpose.
!     -------
!           Deallocation of the working arrays used exclusively by Full-POS

!**   Interface.
!     ---------
!     *CALL* * DEALFPOS*

!     Explicit arguments :  None
!     --------------------
!        Called by FREEMEM

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        DEALLOCATE 

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad    : 28-02-2007 DM-features optimisations in FULL-POS
!      K. Yessad (oct 2010): multi-linear interpolations.
!      G.Mozdzynski : (Jan 2011) OOPS cleaning, use of derived type SL_STRUCT
!      R. El Khatib : 27-Jul-2012 NFPRESOL
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 02-Aug-2016 recode LWIDER_DOM, cleaning
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOM4FPOS , ONLY : NCPHYFP  ,NAPHYFP  ,NIPHYFP  ,NOFPP    ,NOFPH    ,&
 & NOFPS    ,NOFPPV   ,NOFPTH   ,NCPFP    ,NCHFP    ,NCTFP    ,&
 & NCVFP    ,NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,&
 & NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,NISFP    ,&
 & NPFP     ,NHFP     ,NTFP     ,NVFP     ,NSFP     ,NOFP2A   ,&
 & NC2FP    ,NI2FP    ,NOFPI    ,NCIFP    ,NAFPI    ,NIIFP    ,&
 & NIFP     ,NOFPF    ,NCFFP    ,NAFPF    ,NIFFP    ,NFFP

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALFPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*        1.    DEALLOCATE
!               ----------

DEALLOCATE(NOFPP)
DEALLOCATE(NOFPH)
DEALLOCATE(NOFPS)
DEALLOCATE(NOFPPV)
DEALLOCATE(NOFPTH)
DEALLOCATE(NOFPI)
DEALLOCATE(NOFPF)
DEALLOCATE(NCPFP)
DEALLOCATE(NCHFP)
DEALLOCATE(NCTFP)
DEALLOCATE(NCVFP)
DEALLOCATE(NCSFP)
DEALLOCATE(NCIFP)
DEALLOCATE(NCFFP)
DEALLOCATE(NPFP )
DEALLOCATE(NAFPP)
DEALLOCATE(NHFP )
DEALLOCATE(NAFPH)
DEALLOCATE(NTFP )
DEALLOCATE(NAFPT)
DEALLOCATE(NVFP )
DEALLOCATE(NAFPV)
DEALLOCATE(NSFP )
DEALLOCATE(NAFPS)
DEALLOCATE(NIFP )
DEALLOCATE(NAFPI)
DEALLOCATE(NFFP )
DEALLOCATE(NAFPF)
DEALLOCATE(NIPFP)
DEALLOCATE(NIHFP)
DEALLOCATE(NITFP)
DEALLOCATE(NIVFP)
DEALLOCATE(NISFP)
DEALLOCATE(NIIFP)
DEALLOCATE(NIFFP)
DEALLOCATE(NC2FP)
DEALLOCATE(NOFP2A)
DEALLOCATE(NI2FP)
DEALLOCATE(NCPHYFP)
DEALLOCATE(NAPHYFP)
DEALLOCATE(NIPHYFP)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEALFPOS',1,ZHOOK_HANDLE)
END SUBROUTINE DEALFPOS
