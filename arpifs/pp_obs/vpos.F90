SUBROUTINE VPOS(CDCONF,KST,KEND,KPCT,KSTGLO,KFLDSPP,&
                &KFLDAUX,&
                &PVALH,PVBH,KFPLEV,&
                &PUT0 ,PUT0L ,PVIDT0,PVT0 ,PVT0L ,PVORT0,&
                &PTT0 ,PTT0L ,PTT0M ,PQT0 ,PQT0L ,PQT0M ,&
                &PLT0 ,PLT0L ,PLT0M ,PIT0 ,PIT0L ,PIT0M ,&
                &PSPT0,PSPT0L,PSPT0M,PSVT0,PAT0  ,PO3T0 ,PSPD0 ,PSVD0,&
                &PEVT0,POROG,PRCORI,PGM   ,POROGL,POROGM,&
                &PXLEV,KOPLEV,PGPP)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LFPART2
USE YOMDIM   , ONLY : NDGSAL   ,NFLEVG   ,NFPASS   ,NPROMA
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMDPHY  , ONLY : NGP      ,NVRS     ,NVSF     ,NVEXTR   ,NCEXTR
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMGPPB  , ONLY : GPPBUF
USE PTRGP0   , ONLY : MRESVR0  ,MTRENU0  ,MFSNNU0  ,MWRENU0
USE PTRGPD   , ONLY : MVARSF   ,MVEXTRA
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : RDTDZ1   ,NLEXTRAP
USE YOMGEM   , ONLY : VBH      ,VAH
USE PTRGPD   , ONLY : MVVHV    ,MVFZ0F   ,MVVSAB   ,&
           &MVFITM   ,MVVZ0H   ,MVFVEG   ,MVVIVEG  ,MVVARG   ,MVVD2
USE YOMXFUB  , ONLY : XFUBUF
USE YOMXFU   , ONLY : NFDXFU
USE PTRXFU   , ONLY : MXRHCLS   ,MXTCLS  ,MXUCLS   ,MXVCLS

#ifdef DOC

!**** *VPOS*  - VERTICAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        Full-POS interface to POS, to store the post-processed fields
!        one after the other in PGPP. Each post-processed field is treated
!        independently.

!**   INTERFACE.
!     ----------
!       *CALL* *VPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!               INPUT :
!               ------
!        CDCONF    : configuration of work
!        KST,KEND  : first and last column of computations
!        KPCT      : packet number
!        KSTGLO    : end   position in computation vector
!        KFLDSPP   : number of post-processed fields in PGPP
!        KFLDAUX   : number of post-processed in fields
!            For APACHE :
!        PVALH     : output vertical function *A*
!        PVBH      : output vertical function *B*
!        KFPLEV    : number of output vertical levels
!             -----------
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PVIDT0    : divergence  time t
!        PVORT0    : vorticity  time t
!        PSVT0     : passiv scalars time t
!        PSPT0     : surface pressure variable time t
!        PLT0      : liquid water time t
!        PIT0      : solid water time t
!        PEVT0     : <eta dot dp/deta> on top of the atmosphere
!   --  Grid point help arrays
!        POROG     : Orography
!        PRCORI    : Coriolis force
!        PGM       : Map factor
!   --  longitudinal derivatives ---
!        PTT0L     : temperature time t
!        PSPT0L    : surface pressure variable time t
!        PUT0L     : longitudl gradient of u compenent
!        PVT0L     : longitudl gradient of v component
!        POROGL    : orography
!   --  meridional derivatives ---
!        PTT0M     : temperature time t
!        PSPT0M    : surface pressure variable time t
!        POROGM    : orography
!        PXLEV     : values of the post-processing levels
!        KOPLEV    : maximum number of post-processing levels
!               OUTPUT :
!               ------
!        PGPP      : array containing the pp field to be fitted


!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-01-20 Thierry Bergot (spectral filtering for all
!                   fields in PV levels except wind component and Psi/Khi)
!        Modified : 95-03-01 by M.Hamrud (F90 re-write)
!        Modified : MARCH 1997 by K. YESSAD (parallelisation).
!    R. El Khatib : 97-06-02  3 NH fields
!    R. El Khatib : 98-08-27  Adiabatic pp.
!    R. El Khatib : 99-04-01 PEVT0
!    D.Dent       : 99-05-06  Support for log surface pressure
!    R. El Khatib : 99-08-25 Bugfix on surface temperatures 
!    R. El Khatib : 00-07-28 Cleaning
!       D. Dent   : 00-04-12 Support for computation of Montgomery geopotential
!       N. Wedi   : 01-11-08 Correct fullpos extrapolation
!    R. El Khatib : 01-04-23 send RHcls instead of Qcls to PHYMFPOS
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvments
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFLDAUX
INTEGER_M :: KFLDSPP
INTEGER_M :: KFPLEV
INTEGER_M :: KOPLEV
INTEGER_M :: KPCT
INTEGER_M :: KST
INTEGER_M :: KSTGLO


!     ==== CONTROL VARIABLES ===

CHARACTER*1 CDCONF
REAL_B :: PXLEV(KOPLEV)
REAL_B :: PVALH(0:KFPLEV), PVBH(0:KFPLEV)


!     ==== MODEL FIELDS ===

REAL_B :: PUT0  (NPROMA,NFLEVG), PUT0L (NPROMA,NFLEVG)
REAL_B :: PVT0  (NPROMA,NFLEVG), PVT0L (NPROMA,NFLEVG)
REAL_B :: PVIDT0(NPROMA,NFLEVG), PVORT0(NPROMA,NFLEVG)
REAL_B :: PTT0  (NPROMA,NFLEVG), PQT0(NPROMA,NFLEVG)
REAL_B :: PLT0  (NPROMA,NFLEVG), PIT0(NPROMA,NFLEVG)
REAL_B :: PTT0L (NPROMA,NFLEVG), PTT0M(NPROMA,NFLEVG)
REAL_B :: PQT0L (NPROMA,NFLEVG), PQT0M(NPROMA,NFLEVG)
REAL_B :: PLT0L (NPROMA,NFLEVG), PLT0M(NPROMA,NFLEVG)
REAL_B :: PIT0L (NPROMA,NFLEVG), PIT0M(NPROMA,NFLEVG)
REAL_B :: PSPD0 (NPROMA,NFLEVG), PSVD0(NPROMA,NFLEVG)
REAL_B :: PAT0  (NPROMA,NFLEVG), PO3T0(NPROMA,NFLEVG) 
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS)

REAL_B :: PSPT0(NPROMA), PSPT0L(NPROMA), PSPT0M(NPROMA)
REAL_B :: PEVT0(NPROMA)

REAL_B :: POROG(KEND), PRCORI(KEND), PGM(KEND)
REAL_B :: POROGL(KEND),POROGM(KEND)

!     External orography and surface temperature for post-processing :
REAL_B :: ZTSO(NPROMA)
REAL_B :: ZIOROG(NPROMA), ZTSI(NPROMA)
REAL_B :: ZGPP(NPROMA,0:NGP)
REAL_B :: ZXFU(NPROMA,0:NFDXFU)

!    Warning: if LSPRT is .TRUE., then PTT0L and PTT0M contain the
!             gradients of 'TV' rather than those of T


!     ==== POST-PROCESSED FIELDS ===

REAL_B ::     PGPP(NPROMA,KFLDSPP)
REAL_B ::     ZAUX(NPROMA,NFPAUXB)

!     ==== WORKING ARRAYS ===

REAL_B,ALLOCATABLE :: ZIPH(:,:), ZIPF(:,:), ZTSEA(:)
REAL_B :: ZOROG(NPROMA), ZRCORI(NPROMA), ZGM   (NPROMA)
REAL_B :: ZOROGL(NPROMA),ZOROGM(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEXTPTR, JROF, IMSFROST0


!     LOCAL REAL SCALARS
REAL_B :: ZDTDZSG

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------

IEXTPTR=1
ZDTDZSG=RDTDZ1/RG

IF (NGP > 0) THEN
  CALL SC2RDG(GPPBUF,KPCT,KSTGLO,KST,KEND,ZGPP(1:NPROMA,1:NGP))
ENDIF

DO JROF=KST,KEND
  ZOROG (JROF)=POROG (JROF)
  ZRCORI(JROF)=PRCORI(JROF)
  ZGM   (JROF)=PGM   (JROF)
  ZOROGL(JROF)=POROGL(JROF)
  ZOROGM(JROF)=POROGM(JROF)
  IF (LFPART2) THEN
    ZIOROG(JROF)=ZGPP(JROF,MVARSF-1+NVSF)
  ELSE
    ZIOROG(JROF)=ZOROG(JROF)
  ENDIF
ENDDO

IF (LMPHYS) THEN
  DO JROF=KST,KEND
    IF (LFPART2) THEN
      ZTSI(JROF)=ZGPP(JROF,MRESVR0-1+NVRS)
    ELSE
      ZTSI(JROF)=ZGPP(JROF,MTRENU0)
    ENDIF
    ZTSO(JROF)=ZGPP(JROF,MTRENU0)
  ENDDO
ELSE
! ECMWF: only one T profile
!  ZTSI extrapolated from T(NLEXTRAP)
!  ZTSO not used
! Compute surface temperatures :
  ALLOCATE(ZIPH(NPROMA,0:NFLEVG))
  ALLOCATE(ZIPF(NPROMA,NFLEVG))
  ALLOCATE(ZTSEA(NPROMA))
  DO JROF=KST,KEND
    ZIPH(JROF,NFLEVG)=EXP(PSPT0(JROF))
  ENDDO
  CALL GPPRE(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZIPH,ZIPF)
  CALL CTSTAR(NPROMA,KST,KEND,PTT0(1,NLEXTRAP),ZIPH(1,NFLEVG), &
   & ZIPF(1,NLEXTRAP),ZIOROG,ZTSI,ZTSEA)
  DO JROF=KST,KEND
    ZTSO(JROF)=ZTSEA(JROF)+ZDTDZSG*ZOROG(JROF)
  ENDDO
  DEALLOCATE(ZIPH)
  DEALLOCATE(ZIPF)
  DEALLOCATE(ZTSEA)
ENDIF

IF ( NVEXTR > 0.AND.NCEXTR > 0 ) THEN
  IEXTPTR=MVEXTRA
ENDIF

IF (NFDXFU > 0) THEN
  CALL SC2RDG(XFUBUF,KPCT,KSTGLO,KST,KEND,ZXFU(1:NPROMA,1:NFDXFU))
ENDIF


!*       4.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

CALL POS(CDCONF,KST,KEND,PXLEV,KOPLEV,&
 &PVALH,PVBH,KFPLEV,ZIOROG,ZTSI,ZTSO,&
 &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
 &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
 &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
 &PSVD0 ,PEVT0 ,ZOROG ,ZRCORI,ZGM   ,ZOROGL,ZOROGM,&
 &PGPP,KFLDSPP,ZAUX,KFLDAUX,&
 &ZGPP(1,IEXTPTR))

!*       5.    PERFORM PHYSICO-DYNAMIC POST-PROCESSING OVER THE MODEL SURFACE
!              --------------------------------------------------------------

IMSFROST0=MWRENU0+2
CALL PHYMFPOS(NPROMA,KST,KEND,ZOROG ,ZGM   ,PUT0  ,PVT0  ,PTT0  ,PQT0  , &
 & PLT0  ,PIT0  ,PSPT0 ,                                                 &
 & ZGPP(1,MTRENU0),ZGPP(1,MFSNNU0),ZGPP(1,MWRENU0),ZGPP(1,IMSFROST0),    &
 & ZGPP(1,MVVHV),  ZGPP(1,MVFZ0F), ZGPP(1,MVFITM), ZGPP(1,MVVZ0H),       &
 & ZGPP(1,MVFVEG), ZGPP(1,MVVIVEG),ZGPP(1,MVVARG), ZGPP(1,MVVD2),        &
 & ZGPP(1,MVVSAB),                                                       &
 & ZXFU(1,MXTCLS), ZXFU(1,MXRHCLS),ZXFU(1,MXUCLS), ZXFU(1,MXVCLS),       &
 & ZAUX,KFLDAUX,PGPP,KFLDSPP)

!*       6.    WRITE OUT GRIDPOINT FIELDS INTO BUFFERS/WORKFILES
!              -------------------------------------------------

IF (KFLDAUX > 0) THEN
  CALL SC2WRG(GAUXBUF,KPCT,KSTGLO,KST,KEND,ZAUX)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE VPOS
