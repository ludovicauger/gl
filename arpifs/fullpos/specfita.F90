SUBROUTINE SPECFITA(YDSPEC)

!**** *SPECFITA*  - spectral fit of dynamic fields from FA.
!                     and altitude correction on surface fields

!     Purpose.
!     --------
!        To spectrally fit the grid-point pre-processed dynamic data
!        and store all model fields in the appropriate model arrays.
!        Altitude correction is done on surface fields when relevent.

!**   Interface.
!     ----------
!        *CALL* *SPECFITA*

!        Explicit arguments :
!        ------------------
!               None

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        ABOR1
!        Spectral transforms routines
!           REESPE,EREESPE,SPEREE,ESPEREE,UVSPE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      K. YESSAD *METEO-FRANCE* after routines
!       SPECFITASM (prev. named SPECFITA) of RYAD EL KHATIB *METEO-FRANCE*
!       SUSPECADM and WRMLPPA of MPP VALPARAISO team (*METEO-FRANCE*)
!      ORIGINAL : 97-06-12

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-02-19 Substantial re-write to escape a MP barrier
!      R. El Khatib : 03-08-06 gfl
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. El Ouaraini & R. El Khatib : 05-07-28 Add CUF fields.
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      P. Marquet    22 fev 2008 : set ZMAXPHI=4000._JPRB*RG (previous value 3000._JPRB*RG)
!      R. El Khatib  26-Nov-2008  Cleaning
!      K. Yessad (Aug 2009): rewrite vertical interpolator in post-processing.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      R. El Khatib  26-Jul-2012 Bypass direct transforms and spectral fit of
!                    interpolated orography if NFPOS==928
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG
USE YOMSTA   , ONLY : YRSTA
USE YOMLUN   , ONLY : NULOUT
USE YOMXFU   , ONLY : YRXFU
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE SURFACE_FIELDS_MIX, ONLY : YRSURF
USE YOMCT0   , ONLY : LELAM, LSPRT, LAROME, NFPOS
USE YOMGEM   , ONLY : YRGEM
USE YOMOROG  , ONLY : YROROG
USE YOMAFN   , ONLY : TFP_LNSP, TFP_FIS, TFP_U, TFP_V, TFP_T, TFP_WWS, &
 & TFP_PD, TFP_VW, TFP_DYNDS, TFP_CUF1, TFP_CUF2, TFP_CUF3, TFP_CUF4, TFP_CUF5
USE YOMPHY   , ONLY : LMPHYS
USE YOMXFUB  , ONLY : XFUBUF
USE PTRXFU   , ONLY : MXTN, MXTX, MXTCLS
USE YOMCFU   , ONLY : YRCFU
USE YOM_YGFL , ONLY : YGFL
USE YOMGFL   , ONLY : YRGFL
USE YOMGMV   , ONLY : YRGMV
USE PARFPOS  , ONLY : JPOSDYN
USE YOMMCUF  , ONLY : RMCUFGP, NCUFNR
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

CHARACTER(LEN=1) :: CLCONF
CHARACTER(LEN=4),  ALLOCATABLE :: CLPREF(:)
CHARACTER(LEN=12), ALLOCATABLE :: CLSUFF(:)

LOGICAL :: LLSPOR

INTEGER(KIND=JPIM) :: IPT, IFILE, JL, JI, JGFL, IEND, IGFL, JF, JBLK, IOFF, IBL
INTEGER(KIND=JPIM) :: JKGLO, IST ,JROF, JCUFNR, J

INTEGER(KIND=JPIM) :: IGPSP   ! pointers for gridpoint Ln(Ps)
INTEGER(KIND=JPIM) :: IGPU    ! pointers for gridpoint zonal wind
INTEGER(KIND=JPIM) :: IGPV    ! pointers for gridpoint meridional wind
INTEGER(KIND=JPIM) :: IGPT    ! pointers for gridpoint temperature
INTEGER(KIND=JPIM) :: IGPPD   ! pointers for gridpoint NH pressure departure
INTEGER(KIND=JPIM) :: IGPVD   ! pointers for gridpoint NH vertical divergence
INTEGER(KIND=JPIM) :: IGPWW   ! pointers for gridpoint NH true surface velocity
INTEGER(KIND=JPIM) :: IGPCUF(NCUFNR) ! pointers for gridpoint filtred ln(Ps)
INTEGER(KIND=JPIM) :: IGPOR   ! pointers for gridpoint interpolated orography
INTEGER(KIND=JPIM) :: IFLDGP  ! number of gridpoint pseudo-spectral fields to read

INTEGER(KIND=JPIM) :: IPPMP(JPOSDYN) ! pointer of pp fields in gridpoint array
INTEGER(KIND=JPIM), ALLOCATABLE :: ILEV(:)

! ZGPOR, ZFTOR : not fitted, fitted interpolated surface geopotential
! ZGPFI : not fitted output surface geopotential (fitted one is OROG)

REAL(KIND=JPRB) :: ZDIFMAX, ZDTSGDZ, ZMAXPHI
REAL(KIND=JPRB) :: ZGPOR(YRGEM%NGPTOT), ZFTOR(YRGEM%NGPTOT), ZGPFI(YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZDIFINT(YRGEM%NGPTOT), ZDIFOUT(YRGEM%NGPTOT), ZDIF(YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZREEL(YRGEM%NGPTOT), ZSPEC(YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZXFU(YRDIM%NPROMA,XFUBUF%IFIELDS)

REAL(KIND=JPRB), ALLOCATABLE :: ZGPFIELDS(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ereespe.intfb.h"
#include "especrt.intfb.h"
#include "esperee.intfb.h"
#include "etransdirh.intfb.h"
#include "rdpxfa.intfb.h"
#include "reespe.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "specrt.intfb.h"
#include "speree.intfb.h"
#include "sugrcfu.intfb.h"
#include "sugridf.intfb.h"
#include "sugrxfu.intfb.h"
#include "suorog.intfb.h"
#include "transdirh.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPECFITA',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NUMFLDS=>YGFL%NUMFLDS, &
 & YCOMP=>YGFL%YCOMP, &
 & LCUMFU=>YRCFU%LCUMFU, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & YT0=>YRGMV%YT0, YT1=>YRGMV%YT1, &
 & RDTDZ1=>YRSTA%RDTDZ1, &
 & SD_VF=>YRSURF%SD_VF, SP_RR=>YRSURF%SP_RR, SP_SB=>YRSURF%SP_SB, &
 & YSD_VF=>YRSURF%YSD_VF, YSP_RR=>YRSURF%YSP_RR, YSP_SB=>YRSURF%YSP_SB, &
 & LXCLS=>YRXFU%LXCLS, LXFU=>YRXFU%LXFU, LXTTCLS=>YRXFU%LXTTCLS)
!     ------------------------------------------------------------------

!*       1.    SETUP DIMENSIONS AND ALLOCATE DESCRIPTORS ARRAYS
!              ------------------------------------------------

IFLDGP=0
DO JF=1,JPOSDYN
  IFLDGP=IFLDGP+TFP_DYNDS(JF)%ILMOD
ENDDO

ALLOCATE(CLPREF(IFLDGP),CLSUFF(IFLDGP),ILEV(IFLDGP))
IF (.NOT. ALLOCATED(RMCUFGP)) ALLOCATE(RMCUFGP(1:NGPTOT,MAX(1,NCUFNR)))

!*       1.    SETUP DESCRIPTORS AND POINTERS
!              ------------------------------

IPT=0
DO JF=1,JPOSDYN
  SELECT CASE (TFP_DYNDS(JF)%ILMOD)
  CASE (1) ! 2D primitive field for the post-processing
    IPPMP(JF)=IPT+1      
    IPT=IPT+1
    IF (IPT > IFLDGP) CALL ABOR1('SPECFITA : ERROR IPT')
    CLPREF(IPT)=TFP_DYNDS(JF)%CLNAME(1:4)
    CLSUFF(IPT)=TFP_DYNDS(JF)%CLNAME(5:)
    ILEV  (IPT)=1
  CASE (2:) ! 3D primitive field for the post-processing
    IPPMP(JF)=IPT+1      
    DO JL=1,NFLEVG
      IPT=IPT+1
      IF (IPT > IFLDGP) CALL ABOR1('SPECFITA : ERROR IPT')
      CLPREF(IPT)='S   '
      CLSUFF(IPT)=TFP_DYNDS(JF)%CLNAME(1:12)
      ILEV  (IPT)=JL
    ENDDO
  CASE DEFAULT
    IPPMP(JF)=0 
  END SELECT
ENDDO

! Specific pointers needed because of specfic treatments :
IGPOR  =IPPMP(TFP_FIS%ICOD)
IGPSP  =IPPMP(TFP_LNSP%ICOD)
IGPU   =IPPMP(TFP_U%ICOD)
IGPV   =IPPMP(TFP_V%ICOD)
IGPT   =IPPMP(TFP_T%ICOD)
IGPPD  =IPPMP(TFP_PD%ICOD)
IGPVD  =IPPMP(TFP_VW%ICOD)
IGPWW  =IPPMP(TFP_WWS%ICOD)
IF (NCUFNR>=1) IGPCUF(1)=IPPMP(TFP_CUF1%ICOD)
IF (NCUFNR>=2) IGPCUF(2)=IPPMP(TFP_CUF2%ICOD)
IF (NCUFNR>=3) IGPCUF(3)=IPPMP(TFP_CUF3%ICOD)
IF (NCUFNR>=4) IGPCUF(4)=IPPMP(TFP_CUF4%ICOD)
IF (NCUFNR>=5) IGPCUF(5)=IPPMP(TFP_CUF5%ICOD)

!*       2.    READ AND DISTRIBUTE GRID-POINT PRE-PROCESSED FIELDS
!              ---------------------------------------------------

IFILE=5
IST=1

!        2.1   Read pseudo-spectral fields

ALLOCATE(ZGPFIELDS(NGPTOT,IFLDGP))
CALL RDPXFA(ZGPFIELDS,CLPREF,ILEV,CLSUFF,IFLDGP,IFILE)
DEALLOCATE(CLPREF,CLSUFF,ILEV)
ZGPOR(1:NGPTOT)=ZGPFIELDS(1:NGPTOT,IGPOR)

!        2.2   Surface gridpoint fields

LLSPOR=.FALSE.
CALL SUGRIDF(IFILE,ZSPEC,LLSPOR)
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  DO JI=IST,IEND
    ZGPFI(JI+JKGLO-1)=SD_VF(JI,YSD_VF%YFP1%MP,IBL)
  ENDDO
ENDDO

IF (LCUMFU) THEN
  CALL SUGRCFU(IFILE)
ENDIF

IF (LXFU) THEN
  CALL SUGRXFU(IFILE)
ENDIF

!*       3.    PRE-COMPUTATIONS
!              ----------------

!*       3.2     Convert NH half level vertical velocity "w" into -G*(Delta w)

IF (IGPWW > 0 .AND. IGPVD > 0) THEN
  DO JL=IGPVD+1,IGPVD+NFLEVG-1
    DO JROF=1,NGPTOT
      ZREEL(JROF)=-RG*(ZGPFIELDS(JROF,JL)-ZGPFIELDS(JROF,JL-1))
      ZGPFIELDS(JROF,JL-1)=ZREEL(JROF)
    ENDDO
  ENDDO
  DO JROF=1,NGPTOT
    ZREEL(JROF)=-RG*(ZGPFIELDS(JROF,IGPWW)-ZGPFIELDS(JROF,IGPVD+NFLEVG-1))
    ZGPFIELDS(JROF,IGPVD+NFLEVG-1)=ZREEL(JROF)
  ENDDO
ENDIF

!*       4.    SPECTRAL FITS
!              -------------

!        4.1 Fill gmv

IF (NFPOS /= 928) THEN
  IF(.NOT.ALLOCATED(YRGMV%GMVT1))  ALLOCATE(YRGMV%GMVT1 (NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
  IF(.NOT.ALLOCATED(YRGMV%GMVT1S)) ALLOCATE(YRGMV%GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
  YRGMV%GMVT1 (:,:,:,:)=0.0_JPRB
  YRGMV%GMVT1S(:,:,:)  =0.0_JPRB
  DO JBLK=1,NGPBLKS
    IOFF=(JBLK-1)*NPROMA
    DO JL=1,NFLEVG
      DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
        IF (IGPU  > 0) YRGMV%GMVT1(JI,JL,YT1%MU,  JBLK)=ZGPFIELDS(JI+IOFF,IGPU+JL-1)
        IF (IGPV  > 0) YRGMV%GMVT1(JI,JL,YT1%MV,  JBLK)=ZGPFIELDS(JI+IOFF,IGPV+JL-1)
        IF (IGPT  > 0) YRGMV%GMVT1(JI,JL,YT1%MT,  JBLK)=ZGPFIELDS(JI+IOFF,IGPT+JL-1)
        IF (IGPPD > 0) YRGMV%GMVT1(JI,JL,YT1%MSPD,JBLK)=ZGPFIELDS(JI+IOFF,IGPPD+JL-1)
        IF (IGPVD > 0) YRGMV%GMVT1(JI,JL,YT1%MSVD,JBLK)=ZGPFIELDS(JI+IOFF,IGPVD+JL-1)
      ENDDO
    ENDDO
    DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
      IF (IGPSP > 0)   YRGMV%GMVT1S(JI,YT1%MSP,   JBLK)=ZGPFIELDS(JI+IOFF,IGPSP)
    ENDDO
  ENDDO
ELSE
  IF (ALLOCATED(YRGMV%GMV))  DEALLOCATE(YRGMV%GMV)
  IF (ALLOCATED(YRGMV%GMVS)) DEALLOCATE(YRGMV%GMVS)
  ALLOCATE(YRGMV%GMV (NPROMA,NFLEVG,YT0%NDIM,NGPBLKS))
  ALLOCATE(YRGMV%GMVS(NPROMA,YT0%NDIMS,NGPBLKS))
  YRGMV%GMV (:,:,:,:)=0.0_JPRB
  YRGMV%GMVS(:,:,:)  =0.0_JPRB
  DO JBLK=1,NGPBLKS
    IOFF=(JBLK-1)*NPROMA
    DO JL=1,NFLEVG
      DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
        IF (IGPU  > 0) YRGMV%GMV(JI,JL,YT0%MU,  JBLK)=ZGPFIELDS(JI+IOFF,IGPU+JL-1)
        IF (IGPV  > 0) YRGMV%GMV(JI,JL,YT0%MV,  JBLK)=ZGPFIELDS(JI+IOFF,IGPV+JL-1)
        IF (IGPT  > 0) YRGMV%GMV(JI,JL,YT0%MT,  JBLK)=ZGPFIELDS(JI+IOFF,IGPT+JL-1)
        IF (IGPPD > 0) YRGMV%GMV(JI,JL,YT0%MSPD,JBLK)=ZGPFIELDS(JI+IOFF,IGPPD+JL-1)
        IF (IGPVD > 0) YRGMV%GMV(JI,JL,YT0%MSVD,JBLK)=ZGPFIELDS(JI+IOFF,IGPVD+JL-1)
      ENDDO
    ENDDO
    DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
      IF (IGPSP > 0)   YRGMV%GMVS(JI,YT0%MSP,   JBLK)=ZGPFIELDS(JI+IOFF,IGPSP)
    ENDDO
  ENDDO
ENDIF

DO JCUFNR=1,NCUFNR
  IF (IGPCUF(JCUFNR) > 0) RMCUFGP(1:NGPTOT,JCUFNR)=ZGPFIELDS(1:NGPTOT,IGPCUF(JCUFNR))
ENDDO

!        4.2 Fill gfl 

IF (NFPOS /= 928) THEN
  IF(.NOT.ALLOCATED(YRGFL%GFLT1))  ALLOCATE(YRGFL%GFLT1(NPROMA,NFLEVG,NDIM1,NGPBLKS))
  IF(.NOT.ALLOCATED(YRGFL%GFL  ))  ALLOCATE(YRGFL%GFL  (NPROMA,NFLEVG,NDIM ,NGPBLKS))
  YRGFL%GFLT1(:,:,:,:)=0.0_JPRB
  YRGFL%GFL  (:,:,:,:)=0.0_JPRB
  DO JF=1,JPOSDYN
    SELECT CASE (TFP_DYNDS(JF)%ILMOD)
    CASE (1:) 
      DO JGFL=1,NUMFLDS
        IF (TFP_DYNDS(JF)%CLNAME == YCOMP(JGFL)%CNAME) THEN
          DO JBLK=1,NGPBLKS
            IOFF=(JBLK-1)*NPROMA
            DO JL=1,NFLEVG
              IGFL=IPPMP(JF)+JL-1
              IF (YCOMP(JGFL)%LSP) THEN
                DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
                  YRGFL%GFLT1(JI,JL,YCOMP(JGFL)%MP1,JBLK)=ZGPFIELDS(JI+IOFF,IGFL)
                ENDDO
              ELSEIF(YCOMP(JGFL)%LGP) THEN
                DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
                  YRGFL%GFL(JI,JL,YCOMP(JGFL)%MP,JBLK)=ZGPFIELDS(JI+IOFF,IGFL)
                ENDDO
              ELSE
                CALL ABOR1('SPECFITA : GFL NEITHER SP NOR GP')
              ENDIF
            ENDDO
          ENDDO
        ENDIF
      ENDDO
    END SELECT
  ENDDO
ELSE
  IF (ALLOCATED(YRGFL%GFL)) DEALLOCATE(YRGFL%GFL)
  IF(.NOT.ALLOCATED(YRGFL%GFL))  ALLOCATE(YRGFL%GFL  (NPROMA,NFLEVG,NDIM ,NGPBLKS))
  YRGFL%GFL  (:,:,:,:)=0.0_JPRB
  DO JF=1,JPOSDYN
    SELECT CASE (TFP_DYNDS(JF)%ILMOD)
    CASE (1:) 
      DO JGFL=1,NUMFLDS
        IF (TFP_DYNDS(JF)%CLNAME == YCOMP(JGFL)%CNAME) THEN
          DO JBLK=1,NGPBLKS
            IOFF=(JBLK-1)*NPROMA
            DO JL=1,NFLEVG
              IGFL=IPPMP(JF)+JL-1
              DO JI=1,MIN(NPROMA,NGPTOT-IOFF)
                YRGFL%GFL(JI,JL,YCOMP(JGFL)%MP,JBLK)=ZGPFIELDS(JI+IOFF,IGFL)
              ENDDO
            ENDDO
          ENDDO
        ENDIF
      ENDDO
    END SELECT
  ENDDO
ENDIF

DEALLOCATE(ZGPFIELDS)

IF (NFPOS /= 928) THEN
  IF (LELAM) THEN
    CLCONF='U'
    CALL ETRANSDIRH(CLCONF, YDSPEC)
  ELSE
    CLCONF='A'
    CALL TRANSDIRH(CLCONF, YDSPEC)
  ENDIF
! Deallocations of GMVT1,GMVT1S,GFLT1 are performed inside (E)TRANSDIRH
! under condition with OPENMP
ENDIF

!        4.2   Interpolated & output orographies

IF (NFPOS /= 928) THEN
! Fit interpolated orography
  IF (LELAM) THEN
    ZREEL(:)=ZGPOR(:)
    CALL EREESPE(1,1,ZSPEC,ZREEL)
    CALL ESPEREE(1,1,ZSPEC,ZFTOR)
  ELSE
    ZREEL(:)=ZGPOR(:)
    CALL REESPE(1,1,ZSPEC,ZREEL)
    CALL SPEREE(1,1,ZSPEC,ZFTOR)
  ENDIF
ENDIF

! Fit output orography
IF (LELAM) THEN
  ZREEL(:)=ZGPFI(:)  
  CALL EREESPE(1,1,ZSPEC,ZREEL)
  CALL SUOROG(ZSPEC)
ELSE
  ZREEL(:)=ZGPFI(:)
  CALL REESPE(1,1,ZSPEC,ZREEL)
  CALL SUOROG(ZSPEC)
ENDIF

ZDTSGDZ=RDTDZ1/RG
ZMAXPHI=4000._JPRB*RG

IF (NFPOS /= 928) THEN
  ZDIFINT(:)=ZFTOR(:)-ZGPOR(:)
  ZDIFMAX=0.0_JPRB
  DO JI=1,NGPTOT
    ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFINT(JI)))
  ENDDO
  WRITE (NULOUT,FMT='(''MAXIMUM LOCAL DIFFERENCE BETWEEN FITTED AND '',&
   & ''UNFITTED INTERPOLATED OROGRAPHIES : '',F9.2, '' J/kg '')') ZDIFMAX  
  WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',F9.2,'' J/kg '')') ZMAXPHI
  IF (ZDIFMAX > ZMAXPHI) THEN
    WRITE (NULOUT,FMT='('' TOO MUCH DIFFERENCE '')')
    CALL ABOR1('SPECFITA : ABOR1 CALLED')
  ENDIF
  DO JROF=1,NGPTOT
    ZDIFINT(JROF)=ZDTSGDZ*ZDIFINT(JROF)
  ENDDO
ENDIF

DO JROF=1,NGPTOT,NPROMA
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JROF+1)
  IBL=(JROF-1)/NPROMA+1
  DO J=JROF,JROF+IEND-IST
    ZDIFOUT(J) = YROROG(IBL)%OROG(J-JROF+1)-ZGPFI(J)
  ENDDO
ENDDO
ZDIFMAX=0.0_JPRB
DO JI=1,NGPTOT
  ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIFOUT(JI)))
ENDDO
WRITE (NULOUT,FMT='(''MAXIMUM LOCAL DIFFERENCE BETWEEN FITTED AND '',&
 & ''UNFITTED OUTPUT OROGRAPHIES : '',F9.2, '' J/kg '')') ZDIFMAX  
WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',F9.2,'' J/kg '')') ZMAXPHI
IF (ZDIFMAX > ZMAXPHI) THEN
  WRITE (NULOUT,FMT='('' TOO MUCH DIFFERENCE '')')
  CALL ABOR1('SPECFITA : ABOR1 CALLED')
ENDIF
DO JROF=1,NGPTOT
  ZDIFOUT(JROF)=ZDTSGDZ*ZDIFOUT(JROF)
ENDDO

IF (NFPOS /= 928) THEN
  DO JROF=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JROF+1)
    IBL=(JROF-1)/NPROMA+1
    DO J=JROF,JROF+IEND-IST
      ZDIF(J)=ZFTOR(J)-YROROG(IBL)%OROG(J-JROF+1)
    ENDDO
  ENDDO
  ZDIFMAX=0.0_JPRB
  DO JI=1,NGPTOT
    ZDIFMAX=MAX(ZDIFMAX,ABS(ZDIF(JI)))
  ENDDO
  WRITE (NULOUT,FMT='(''MAXIMUM LOCAL DIFFERENCE BETWEEN FITTED OUTPUT'',&
   & '' AND FITTED INTERPOLATED OROGRAPHIES :  '',F9.2, '' J/kg '')') ZDIFMAX  
ENDIF

!        4.3   Vertical corrections for temperatures and save corrected interpolated orography

DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IF (NFPOS /= 928) THEN
!   Save the fitted interpolated orography
    DO JI=IST,IEND
      SD_VF(JI,YSD_VF%YFP1%MP,IBL)=ZFTOR(JI+JKGLO-1)
    ENDDO
    IF (LMPHYS) THEN
!     Correct interpolated surface temperature and output surface temperature
      DO JI=IST,IEND
        SP_RR(JI,YSP_RR%YFP1%MP,IBL) = SP_RR(JI,YSP_RR%YFP1%MP,IBL)+ZDIFINT(JI+JKGLO-1)
        SP_RR(JI,YSP_RR%YT%MP,IBL)   = SP_RR(JI,YSP_RR%YT%MP,IBL)  +ZDIFOUT(JI+JKGLO-1)
      ENDDO
    ENDIF
  ELSE
!   Save the not-fitted interpolated orography
    DO JI=IST,IEND
      SD_VF(JI,YSD_VF%YFP1%MP,IBL)=ZGPOR(JI+JKGLO-1)
    ENDDO
    IF (LMPHYS) THEN
!     Correct output surface temperature only
      DO JI=IST,IEND
        SP_RR(JI,YSP_RR%YT%MP,IBL)   = SP_RR(JI,YSP_RR%YT%MP,IBL)  +ZDIFOUT(JI+JKGLO-1)
      ENDDO
    ENDIF
  ENDIF
  IF (LMPHYS.AND..NOT.LAROME) THEN
!   Correct output deep soil temperature
    DO JI=IST,IEND
      SP_SB(JI,1,YSP_SB%YT%MP,IBL) = SP_SB(JI,1,YSP_SB%YT%MP,IBL)+ZDIFOUT(JI+JKGLO-1)
    ENDDO
  ENDIF
  IF (LXCLS.OR.LXTTCLS) THEN
    CALL SC2RDG(XFUBUF,JKGLO,IST,IEND,ZXFU)
    IF (LXCLS) THEN
      DO JI=IST,IEND
        ZXFU(JI,MXTCLS)=ZXFU(JI,MXTCLS)+ZDIFOUT(JI+JKGLO-1)
      ENDDO
    ENDIF
    IF (LXTTCLS) THEN
      DO JI=IST,IEND
        ZXFU(JI,MXTX)=ZXFU(JI,MXTX)+ZDIFOUT(JI+JKGLO-1)
        ZXFU(JI,MXTN)=ZXFU(JI,MXTN)+ZDIFOUT(JI+JKGLO-1)
      ENDDO
    ENDIF
    CALL SC2WRG(XFUBUF,JKGLO,IST,IEND,ZXFU)
  ENDIF
ENDDO

!*       5.    COMPUTE RT FROM T AND Q
!              -----------------------

IF (LSPRT .AND. NFPOS /= 928) THEN
  IF (LELAM) THEN
    CALL ESPECRT(0)
  ELSE
    CALL SPECRT(0,YDSPEC)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPECFITA',1,ZHOOK_HANDLE)
END SUBROUTINE SPECFITA
