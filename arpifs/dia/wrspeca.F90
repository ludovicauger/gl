SUBROUTINE WRSPECA(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,YDFACTX)

!**** *WRSPECA*  - Write the spectral fields to FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Write the spectral fields of the model to ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *WRSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        SPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        see below

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Stjepan IVATEK-SAHDAN and Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original : 01-04-17 from suspeca
!   Modified 02-03-08 C. Fischer - rescaling of new NH variables
!   Modified 02-09-30 P. Smolikova - rescaling of d4 in NH
!   R. El Khatib : 03-08-05 gfl+remove dummies since it it called only here.
!   O.Spaniel    : 03-04-15 cleaning-see interface wrspeca.h
!   R. El Khatib : 03-04-17 Cleanups
!   Modified 03-05-01 A. Bogatchev - check sizes and gnhpdvdconv
!   G. Hello : supress the call to gnhpdvdconv
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   P.Termonia: 03-09-01 writing RMCUFFP
!   D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!   Y. Bouteloup : 05-10-18 YCVGQ not write even it is spectral
!   Y. Seity     : 23-06 2006: remove YCVGQ specificities and replace by more
!                  general tests on LREQOUT
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   R. El Khatib : 15-Sep-2008 I/O savings
!   R. El Khatib : 07-Aug-2009 Bugfix for GRIB 1 encoding
!   R. El Khatib : 30-Mar-2010 reduce overhead of call to spreord
!   P. Marguinaud: 18-May-2010 Use one file / NSTROUT proc (NDISTIO(1)==1)
!   R. El Khatib : 01-Feb-2012 Extend I/O processors up to NPRTRV*NSTROUT
!   R. El Khatib 10-Aug-2011 NIOLEVG management
!   P. Marguinaud : 26-Apr-2012 : Refactor using IOSPECA_MOD
!   P. Marguinaud : 11-Sep-2012 : Refactor using WRGATHFLNM, IOMULTIBUF_MOD, DIWRSPEC_MOD, 
!                                 IOFLDDESC_MOD, MFIOOPTS_MOD, WRFLDCW_MOD + Compress data with OpenMP
!   P. Marguinaud : 10-Oct-2013 : Use FACTX, GATH_SPEC, EGATH_SPEC; remove field
!                                 based IO server mode
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LWRSPECA_GP, LELAM
USE YOMMP0   , ONLY : MYSETV, MYSETW, NSTROUT, NPRTRV, NPRTRW, NPROC
USE YOMTAG, ONLY : MTAG_MFIO_WRSPECA
USE IOSPECA_MOD, ONLY : IOSPECA_SELECTD,&
                      & IOSPECA_SELECTF,&
                      & IOSPECA_START,&
                      & IOSPECA_COUNT,&
                      & IOSPECA_FINISH,&
                      & IOSPECA_VSETOFF,&
                      & IOSPECA_CTX,&
                      & NSPECACT_WRITE

USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE IOCPTDESC_MOD, ONLY : IOCPTDESC

USE FACTX_MOD, ONLY : FACTX, COMPACTFLD

!      -----------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (FACTX), INTENT(INOUT) :: YDFACTX ! logical unit for file
#include "wrgathflnm.intfb.h"
#include "sumpioh.intfb.h"
#include "set2pe.intfb.h"
#include "wrspeca_gp.intfb.h"
#include "egath_spec.h"
#include "gath_spec.h"

!      -----------------------------------------------------------

!     ISTROUT: maximum number of I/O procs on a V-set
!     IFLDSPG: total number of fields to read
!     IFLDSCH: number of fields in each V-set
!     IVSETOFF: V-set offset for re-ordered fields
!     INFD   : number of fields in the current chunk for each I/O processor
!              (local variable with respect to the V-set)
!     IFLDOFF: fields offset after distribution among ISTROUT procs.
!              (local variable with respect to the V-set)
!     ZDATA  : a spectral field written to file
!     ZSPBUFG: a chunk of of spectral buffer fields to distribute (global fields)
!     ZSPBUFL: local fields
!     ZVALCO : packed fields to write out
!     ISIZPK : dimension of a field for packing

INTEGER(KIND=JPIM) :: IFLDSPG, JSETV
INTEGER(KIND=JPIM) :: JSETW, ISIZPK, JFLDG1, JFLDG2
INTEGER(KIND=JPIM) :: ISTROUT, IPROC, INFL

INTEGER(KIND=JPIM), POINTER  :: INFD(:), IFLDOFF(:)                             ! Current V-set
INTEGER(KIND=JPIM)           :: INFD_PROC (NPROC), IFLDOFF_PROC (NPROC)
INTEGER(KIND=JPIM), TARGET   :: INFD_ALLVSETS (NPRTRW,NPRTRV), IFLDOFF_ALLVSETS (NPRTRW,NPRTRV)

INTEGER(KIND=JPIM) :: IFLDSCH (NPRTRV), IVSETOFF (NPRTRV)
TYPE (IOCPTDESC),    ALLOCATABLE :: YLCPDSC (:)
TYPE (IOFLDDESC),    ALLOCATABLE :: YLFLDSC (:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZSPBUFG(:,:), ZSPBUFL(:,:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZVALCO(:,:)

INTEGER(KIND=JPIM),  ALLOCATABLE :: ITO (:)
TYPE (IOSPECA_CTX) :: YLIOSP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WRSPECA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, NSPEC2G=>YDDIM%NSPEC2G, &
 & NPOSSP=>YDMP%NPOSSP)
!      -----------------------------------------------------------

IF (LWRSPECA_GP) THEN
  CALL WRSPECA_GP(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,YDFACTX)
  IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

CALL IOSPECA_COUNT(YDGEOMETRY%YRDIMV,NSPECACT_WRITE, IFLDSPG)

IF (IFLDSPG == 0) THEN
  IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

ISTROUT=MIN(NPRTRW,NSTROUT)

CALL IOSPECA_START(YDGEOMETRY,YDGFL,YDGFL5,NSPECACT_WRITE, YLIOSP)


ALLOCATE (YLFLDSC(IFLDSPG))

CALL IOSPECA_SELECTD(YDGEOMETRY,NSPECACT_WRITE, YLFLDSC)

CALL IOSPECA_VSETOFF (YLFLDSC%IVSET, IFLDSCH, IVSETOFF)

ISIZPK = MAXVAL (YLFLDSC%NSIZPK) ! Overdimension enables to write non-packed data

INFD_PROC = 0_JPIM
IFLDOFF_PROC = 0_JPIM

DO JSETV = 1, NPRTRV

  INFD    => INFD_ALLVSETS (:,JSETV)
  IFLDOFF => IFLDOFF_ALLVSETS (:,JSETV)

  CALL SUMPIOH(NPRTRW,ISTROUT,IFLDSCH(JSETV),INFD,IFLDOFF)

  DO JSETW = 1, NPRTRW

    IF (INFD_ALLVSETS (JSETW,JSETV) == 0) CYCLE

    CALL SET2PE (IPROC, 0, 0, JSETW, JSETV)

    INFD_PROC (IPROC)    = INFD_ALLVSETS (JSETW,JSETV)
    IFLDOFF_PROC (IPROC) = IFLDOFF_ALLVSETS (JSETW,JSETV)

  ENDDO

ENDDO


INFD    => INFD_ALLVSETS (:,MYSETV)
IFLDOFF => IFLDOFF_ALLVSETS (:,MYSETV)
  
INFL = INFD (MYSETW)

ALLOCATE (ZSPBUFG (NSPEC2G,INFL))

ALLOCATE (ITO (IFLDSPG), ZSPBUFL (NSPEC2, SUM (INFD)))

ITO = 0
DO JSETV = 1, NPRTRV
  DO JSETW = 1, NPRTRW
    JFLDG1 = IVSETOFF (JSETV) + IFLDOFF_ALLVSETS (JSETW, JSETV) + 1
    JFLDG2 = IVSETOFF (JSETV) + IFLDOFF_ALLVSETS (JSETW, JSETV) + INFD_ALLVSETS (JSETW, JSETV)
    CALL SET2PE (IPROC, 0, 0, JSETW, JSETV)
    ITO (JFLDG1:JFLDG2) = IPROC
  ENDDO
ENDDO

CALL IOSPECA_SELECTF(YDGEOMETRY,NSPECACT_WRITE, YLIOSP, SUM (INFD), IVSETOFF (MYSETV),&
                    & 0_JPIM, YLFLDSC, ZSPBUFL)

IF (LELAM) THEN
  CALL EGATH_SPEC (KFGATHG=IFLDSPG, KTO=ITO, LDIM1_IS_FLD=.FALSE., KRESOL=NRESOL,&
                 & PSPEC=ZSPBUFL, KVSET=YLFLDSC%IVSET, PSPECG=ZSPBUFG)
ELSE
  CALL GATH_SPEC (KFGATHG=IFLDSPG, KTO=ITO, LDIM1_IS_FLD=.FALSE., KRESOL=NRESOL,&
                & PSPEC=ZSPBUFL, KVSET=YLFLDSC%IVSET, PSPECG=ZSPBUFG)
ENDIF

IF (YDFACTX%YIOOPTS%LDOCP) THEN

  ALLOCATE (ZVALCO (ISIZPK, INFL), YLCPDSC (INFL))

  JFLDG1=IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+1
  JFLDG2=IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+INFL

  CALL COMPACTFLD (YDFACTX, YLFLDSC (JFLDG1:JFLDG2), ZSPBUFG, YLCPDSC, ZVALCO)

  CALL WRGATHFLNM(YDGEOMETRY,YDSURF,1_JPIM, INFL, ISIZPK, INFD_PROC, IFLDOFF_PROC, ZVALCO,&
                 & YLCPDSC, YDFACTX=YDFACTX, KTAG=MTAG_MFIO_WRSPECA)

  DEALLOCATE (ZVALCO, YLCPDSC)

ENDIF

DEALLOCATE(ITO, ZSPBUFL)
   
DEALLOCATE(ZSPBUFG)

DEALLOCATE(YLFLDSC)

CALL IOSPECA_FINISH(YDGEOMETRY,NSPECACT_WRITE, YLIOSP)

END ASSOCIATE
END ASSOCIATE

IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)
END SUBROUTINE WRSPECA

