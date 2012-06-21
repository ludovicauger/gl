SUBROUTINE CPCLIMO(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,PDLAT,&
 & PDLO,PDLO1,PDLO2,PDLO3,PFIELD,KFPRGP)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,LELAM
USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,&
 & NDGENG   ,NDGENL   ,NDLON    ,NDGUNG   ,NDGUXG   ,&
 & NDLUNG   ,NDLUXG   ,NDGSAFPH ,NDGENFPH ,NPROMA     
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
USE YOMLEG   , ONLY : RLATIG
USE YOMDPHY  , ONLY : NGP
USE PTRGPD   , ONLY : MVFITM
USE YOMGPPB  , ONLY : GPPBUF
USE YOMSC2   , ONLY : NFPWIDE
USE YOMMP    , ONLY : NFPSTA   ,NFPONL   ,NFPOFF   ,&
 & NFPEXT   ,NAFPB1   ,NFRSTLOFF,NFPCOMM  ,&
 & NFPPROCS ,NFPMPBUFSZ,NFPRPT  ,NFPSPT   ,&
 & NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,&
 & NFPCORE,&
 & MYFRSTACTLAT,MYLSTACTLAT  
USE YEMGEO   , ONLY : EDELY
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMAFN   , ONLY : GFP_LSM
USE PTRFP4   , ONLY : YRQGFP
USE TYPE_FPRQPHYS, ONLY : ALLOCATE_FPRQPHY

#ifdef DOC

!**** *CPCLIMO*  - INTERPOLATION OF LAND-SEA MASK

!     PURPOSE.
!     --------
!        To interpolate land-sea mask, prior to interpolation : 
!        needed to compute weights afterward (taking into account the
!        land-sea mask) when external climatology is missing.
!        Extracts fields from buffer/workfile or array,
!        then performs horizontal interpolations.

!**   INTERFACE.
!     ----------
!       *CALL* *CPCLIMO*

!        EXPLICIT ARGUMENTS
!        --------------------

!     INPUT:
!      KBINL    : Options for choice of interpolations:
!                 = 0 ==> 12 points interpolation
!                 = 1 ==> bilinear interpolation
!      KLA      : Latitude index of the point numbered 1
!      KLON     : Longitude index of the point numbered 7
!      KLONN    : Longitude index of the point numbered 13
!      KLOS     : Longitude index of the point numbered 9
!      KLOSS    : Longitude index of the point numbered 15
!      PDLAT    : Meridian linear weight.
!      PDLO     : Zonal linear weight for the latitude of the point numbered 5.
!      PDLO1    : Zonal linear weight for the latitude of the point numbered 1.
!      PDLO2    : Zonal linear weight for the latitude of the point numbered 3.
!      PDLO3    : Zonal linear weight for the latitude of the point numbered 11.
!      KFPRGP   : Number of output points.
!     OUTPUT:
!      PFIELD   : Output field array.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!         MIOBUFR, MIOSREC, SC2RDG, SUHOW2, SUEHOW2, FPSCAW, FPINT12.
!         INIPEX, EXTMERB, EXTPOLB for SM code.
!         SLCOMM, SLEXTPOL for DM code.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        K.YESSAD : (MARCH 1997):
!          - optimisations.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of bugs and false comments.
!        C.Fischer: 97-11-13 Plug in SUEHOW2 for Aladin
!        K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!          relative to the halo.
!          - call to FPEXTPOL replaced by call to SLEXTPOL.
!          - call to FPREAD+FPWRIT replaced by call to SLCOMM.
!          - call to FPADD3P replaced by a simple memory transfer.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0, LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE, LLPOLE in 'CALL FPSCAW' and 'CALL SUHOW2'
!          - removal of LRPOLE in 'CALL INIPEX'.
!        R. El Khatib : 98-09-15 New FPINT12 + FPCORPHY ; land-sea mask only
!        D. Giard : 99-07-26 new management of bilinear interpolations
!        J. Boutahar: 2000-03-01 new treatment of the Lakes in Fullpos 
!        G. Mozdzynski: 02-10-01 support for radiation on-demand comms
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPRGP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBINL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLA(KFPRGP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON(KFPRGP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLONN(KFPRGP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOS(KFPRGP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLOSS(KFPRGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KFPRGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KFPRGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO1(KFPRGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO2(KFPRGP) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO3(KFPRGP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFIELD(KFPRGP) 
! * OUTPUT:
! * LOCAL ARRAYS:

REAL(KIND=JPRB)    :: ZGPP(NPROMA,NGP)
REAL(KIND=JPRB)    :: ZW(KFPRGP,4*NFPWIDE)
REAL(KIND=JPRB),ALLOCATABLE :: ZBUF(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZPARFP1(:)

INTEGER(KIND=JPIM) :: ISTALAT(NDGSAFPH:NDGENFPH)
INTEGER(KIND=JPIM) :: IL0(KFPRGP,NFPWIDE+1)
INTEGER(KIND=JPIM) :: ICLAC(KFPRGP)

LOGICAL   :: LLCLI(1), LLNIL(1), LLINT(1)

INTEGER(KIND=JPIM) :: IDIM1N, IDIM1X, IDIM2N, IDIM2X, IEND, IFLDOFF, IFLDSIZB, IFLDX, &
 & IPKT, IST, ISTROW, IFPWIDE, JKGLO, JROF, IDUMARR(2)  

LOGICAL :: LLAUX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fpcorphy.intfb.h"
#include "fpintphy.intfb.h"
#include "fpsampl.intfb.h"
#include "fpscaw.intfb.h"
#include "sc2rdg.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "suehow2.intfb.h"
#include "suhow2.intfb.h"
!     ------------------------------------------------------------------

!*    1. COMPUTE STANDART WEIGHTS FOR HORIZONTAL INTERPOLATIONS
!        ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLIMO',0,ZHOOK_HANDLE)
IF (NFPWIDE > 0) THEN
  IF (LELAM) THEN
    CALL SUEHOW2(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,&
     & KBINL,KFPRGP,KLA,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,ZW)  
  ELSE
    CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,RLATIG(NDGSAFPH+NFRSTLOFF),&
     & KBINL,KFPRGP,KLA,&
     & PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZW)  
  ENDIF
ENDIF

!*    2. INTERPOLATE MODEL FIELDS.
!        -------------------------

!*    2.1 Preliminary initialisations

IFLDX=1
IPKT=1

ISTALAT(NDGSAFPH:NDGENFPH)=NFPOFF(NDGSAFPH:NDGENFPH)
IDIM1N=1-NDLON
IDIM1X=NDLON+NDLON
IDIM2N=NDGSAL-NFPWIDE
IDIM2X=NDGENL+NFPWIDE
IFLDOFF=NAFPB1

CALL FPSCAW(NFRSTLOFF,&
 & NPROMA,KFPRGP,1,KFPRGP,NDGSAFPH,NDGENFPH,&
 & IDIM1N,IDIM1X,IDIM2N,IDIM2X,&
 & NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & IFLDX,ISTALAT,NFPEXT,NFPWIDE,ISTROW,&
 & KLONN,KLON,KLOS,KLOSS,KLA,IL0,1)  

ALLOCATE(ZPARFP1(IFLDX))
ZPARFP1=1.0_JPRB

!*    2.3 Extract field and put it in interpolation buffer

ALLOCATE(ZBUF(IFLDOFF,IPKT))

IST=1

DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(GPPBUF,1,JKGLO,IST,IEND,ZGPP)
  DO JROF=IST,IEND
    ZBUF(NFPCORE(JROF+JKGLO-1),1)=ZGPP(JROF,MVFITM)
  ENDDO
ENDDO

IF (NPROC > 1) THEN
  CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,NFPRPT,&
   & NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,NFPCOMM,&
   & IDUMARR,IDUMARR,IDUMARR,&
   & IFLDX,.FALSE.,ZBUF)  
ENDIF

CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,&
 & NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
 & NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
 & IDUMARR,IDUMARR,IDUMARR,&
 & IFLDX,ZBUF,ZPARFP1)  

!*    2.4  Interpolations & corrections all (local) points at once,
!          rather than per NFPROMAL packets (not yet possible) :

CALL ALLOCATE_FPRQPHY(YRQGFP,1,1,1)
YRQGFP%ICOD(1)=GFP_LSM%ICOD
YRQGFP%ILEV(1)=1
YRQGFP%IVEC(1)=0

IFLDSIZB=IFLDOFF*IPKT
IF (KBINL == 1) THEN
  IFPWIDE=1
ELSE
  IFPWIDE=3
ENDIF

LLCLI(:)=.FALSE.
LLNIL(:)=.FALSE.
LLINT(:)=.FALSE.
IF (LFPOSHOR) THEN
! Interpolation : 
  CALL FPINTPHY(1,IFLDOFF,1,KFPRGP,PFIELD,ZW,ZW,ZBUF,IL0,KFPRGP,1,IFLDSIZB, &
   & IFPWIDE,LLCLI,LLNIL,LLINT)  
! Correction : 
  LLAUX=.FALSE.
  ICLAC(:)=0
  CALL FPCORPHY(1,KFPRGP,KFPRGP,1,PFIELD,1,PFIELD,ICLAC,1,PFIELD,LLAUX)
ELSE
! Sampling :
  CALL FPSAMPL(1,1,KFPRGP,KFPRGP,IFLDSIZB,IFLDOFF,1,ZBUF,PFIELD,ZW,IL0, &
   & IFPWIDE,LLCLI,LLINT)  
ENDIF

!*    2.5  Signal event

WRITE(NULOUT,*) 'LAND-SEA MASK COMPUTED FROM MODEL BUFFER'

DEALLOCATE(ZBUF)
DEALLOCATE(ZPARFP1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLIMO',1,ZHOOK_HANDLE)
END SUBROUTINE CPCLIMO
