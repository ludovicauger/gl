SUBROUTINE FPOSHOR(KPCT,KGL1,KBUFP1,KDGSA,KDGEN,PBUF1,KAFPB,&
 &KFLDFPB,KFPB1,KDYN,KPHY,KSTALAT,CDCONF,KBUFP2,PBUF2,KFPB2)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,NDGENG   ,&
            &NDGENL   ,NDLON    ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NFPPHYB  ,NFPDYNB  ,NPROMA
USE YOMSC2   , ONLY : NFPWIDE
USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL
USE YOMFPSC2B, ONLY : NFPINT   ,NFPSTAP
USE YOMFPIOS , ONLY : NIOFPR   ,NPCKFFPR ,NEXPBFPR ,NIOFPW   ,&
            &NPCKFFPW ,NEXPBFPW ,NIOFPD   ,NPCKFFPD ,NEXPBFPD ,&
            &NIOFPP   ,NPCKFFPP ,NEXPBFPP ,LIOFPR   ,LIOFPW   ,&
            &LIOFPD   ,LIOFPP
USE YOMWFPB  , ONLY : NLENWFPBL,WFPBUF   ,NSTAWFPB
USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,MILOS    ,&
           &MILONN   ,MILOSS   ,MWSTD    ,MWLSM    ,MWSTD4   ,MWLSM4   ,&
           &MWIC
USE YOMRFPB  , ONLY : NLENRFPBL,RFPBUF   ,NSTARFPB
USE YOMRFPDS , ONLY : NRFPOS   ,MFPGMO   ,MFPGNXO  ,MFPGNYO  ,MFPFISO
USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
USE YOMFPC   , ONLY : NFPCLI   ,NFPDOM   ,NFPINDYN ,NFPINPHY
USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MATSI    ,MAFIS
USE YOMCT0   , ONLY : LMESSP   ,LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NFPEXT   ,NFRSTLOFF
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMAFN   , ONLY : CNAMPDS  ,CNAMCDS  ,CNAMXDS  ,CNAM3DS  ,CNAM2DS
USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB  ,NSPAFP   ,&
            &NSPDFP   ,NGT0FPB  ,NAUX3FP  ,NGT03FP
USE PTRFP4   , ONLY : NFLDFPP  ,NFLDFPD
USE YOMFPG   , ONLY : LFPOSHOR ,LFPEZO   ,LFPOSBUF
USE YOMFPEZO , ONLY : NSTAFPAUX,NLENAUXFPBL, GFPAUXBUF
USE YOMFPIOE , ONLY : LIOFP2   ,NIOFP2   , NPCKFFP2          ,NEXPBFP2

#ifdef DOC

!**** *FPOSHOR*  - HORIZONTAL POST-PROCESSING

!     PURPOSE.
!     --------
!        PERFORM THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!        Computations are DM-local if distributed memory.

!**   INTERFACE.
!     ----------
!       *CALL* *FPOSHOR*

!        EXPLICIT ARGUMENTS
!        --------------------
!     Variables KBUFP1,KBUFP2 are used only if not distributed memory.

!     All dummy arguments are input ones.

!     KPCT   : packet pointer of the working task
!     KGL1   : first (local) latitude in packet KPCT
!     KBUFP1 : pointer of each packet in buffer 1
!              Used only if not distributed memory.
!     KDGSA  : first dimension of KBUFP1
!     KDGEN  : last dimension of KBUFP1
!     PBUF1  : buffer 1 which contain the fields to interpolate
!     KAFPB  : horizontal dimension of a field in the buffer
!     KFLDFPB: number of fields in buffer
!     KFPB1  : number of packets in buffer 1
!              KFPB1 is necessary equal to 1 if distributed memory.
!     KDYN   : number of dynamic fields in buffer
!     KPHY   : number of physical fields in buffer
!     KSTALAT: start adress of each latitude in rows
!     CDCONF : configuration of work
!     KBUFP2 : pointer of each packet in buffer 2
!              Used only if not distributed memory.
!     PBUF2  : buffer 2 which contain the auxillary surface fields to 
!              interpolate
!     KFPB2  : number of packets in buffer 2
!              KFPB2 is necessary equal to 1 if distributed memory.

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        Calls SC2RDG,SC2WRG,FPSURF,FPINTDYN,FPINTPHY,FPGEO,FPVERT.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-01-03 R. El Khatib (fullpos aladin)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-10-13 R. El Khatib (rotation matrix includes possibly
!                                   the map factor)
!        Modified : 97-07-23 by Cristina Madeira (ISBA Fields in FULL-POS)
!        Modified : 97-10-06 by Adam Dziedzic (ISBA schema Douville Fields)
!        Modified : 98-04-10 R. El Khatib (remove NITMFPP)
!        Modified : 98-03-18 R. El Khatib (interpolated orography)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0, LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE, LLPOLE in 'CALL FPSCAW'.
!        Modified : 98-08-28 R. El Khatib (adiabatic pp.)
!        Modified : 98-09-04 R. El Khatib (modernised handling of interpolations)
!        Modified : 98-09-26 G. Radnoti   (saving aux fields to buffe/workfile)
!        R. El Khatib : 98-10-07 Replace NFPROF by NFPINT
!        D. Giard : 99-07-26 new management of bilinear interpolations
!        J. Boutahar: 2000-03-01:
!             - debugging bilinear interpolation
!             - new treatment of the Lakes in Fullpos
!             - Search of the nearst point, instead of the interpolation.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



!     DUMMY (INPUT):
!     * configuration:
CHARACTER*1,INTENT(IN) :: CDCONF
!     * scalar integers:
INTEGER_M,INTENT(IN) :: KPCT,KDGSA,KDGEN,KAFPB,KFLDFPB
INTEGER_M,INTENT(IN) :: KFPB1,KDYN,KPHY,KFPB2,KGL1
!     * control variables used only if LMESSP=.F.
INTEGER_M,INTENT(IN) :: KBUFP1(KDGSA:KDGEN)
INTEGER_M,INTENT(IN) :: KSTALAT(KDGSA:KDGEN)
INTEGER_M,INTENT(IN) :: KBUFP2(KDGSA:KDGEN)
!     * buffers to be interpolated:
REAL_B,INTENT(IN) :: PBUF1(KAFPB*KFLDFPB*KFPB1)
REAL_B,INTENT(IN) :: PBUF2(KAFPB*NFPVT0*KFPB2)

!     LOCAL:
!     * weights and indexes:
REAL_B :: ZWFP   (NFPROMAL,NWFPOS)
INTEGER_M :: IBOX (NFPROMAL)
INTEGER_M :: ILA  (NFPROMAL)
INTEGER_M :: ILON (NFPROMAL)
INTEGER_M :: ILOS (NFPROMAL)
INTEGER_M :: ILONN(NFPROMAL)
INTEGER_M :: ILOSS(NFPROMAL)
INTEGER_M :: ICLAC(NFPROMAL)
!     * output climatology and geometry:
REAL_B :: ZRFP   (NFPROMAL,NRFPOS)
REAL_B :: ZNORDM(NFPROMAL),ZNORDL(NFPROMAL),Z1SGM2(NFPROMAL)
!     * auxilary surface fields:
REAL_B, ALLOCATABLE :: ZAUX(:,:)
!     * output fields:
REAL_B, ALLOCATABLE :: ZROW(:,:)
!     * working arrays:
INTEGER_M :: IL1(NFPROMAL,NFPWIDE+1), IL2(NFPROMAL,NFPWIDE+1)

REAL_B :: ZDUMM(NFPROMAL,1)

!     Handling horizontal interpolations of physical fields : 
!     LLCLI=.T. if the field is overwritten by the climatology
!     LLNIL=.T. if the field cannot be "directly" interpolated
!     LLINT=.T. if the field is to be interpolated
!     IHINTS : number of times a field has been computed

!     Handling horizontal interpolations of derivatives : 
!     IDER : number of "boxes" for each field in input buffer
 
!     IFPWIDEP : kind of interpolation for physical fields
!     IFPWIDE  : kind of interpolation for dynamical fields
!     IWLSM    : pointer for land-sea mask weights
!     IWSTDP   : pointer for standart weights for physical fields
!     IWSTD    : pointer for standart weights for dynamical fields

LOGICAL, ALLOCATABLE :: LLCLI(:), LLNIL(:), LLINT(:)
LOGICAL, ALLOCATABLE :: LL3D(:)
INTEGER_M, ALLOCATABLE :: IHINTS(:), IDER(:)

CHARACTER, ALLOCATABLE :: CLP(:)*16, CLD(:)*12

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUX3, IDIM1N, IDIM1X, IDIM2N, IDIM2X, IEND, IFPWIDEP, IWSTDP,&
             &IFIELDS, IFLDROW, IFLDSIZB, IFPCT, ISPA2, &
             &ISPA3, ISPD, IST, IWLSM, IWSTD, IFPWIDE, JBSR, JFLD, JFP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLAUX, LLBUF1, LLBUF2


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1. PREPARATIONS AND ALLOCATIONS.
!           -----------------------------

LLBUF1=NFPBSR(KPCT) >= 1

IF (LLBUF1) THEN

!       Size of a field in input buffers
  IFLDSIZB=KAFPB*KFPB1

!       SM/DM aspects
  IF (LMESSP) THEN
    IDIM1N=1-NDLON
    IDIM1X=NDLON+NDLON
    IDIM2N=NDGSAL-NFPWIDE
    IDIM2X=NDGENL+NFPWIDE
  ELSE
    IDIM1N=0
    IDIM1X=NDLON+2
    IDIM2N=NDGSAG
    IDIM2X=NDGENG
  ENDIF

!       Adiabatic/diabatic and quadratic/bilinear aspects 
  IF (LFPOSBUF) THEN
    IF ((LMPHYS.OR.LEPHYS).AND.LFPOSHOR) THEN
      IF (NFPINPHY == 4 .OR. NFPINPHY == 0) THEN
        IWSTDP=MWSTD4
        IWLSM=MWLSM4
        IFPWIDEP=1
      ELSE
        IWSTDP=MWSTD
        IWLSM=MWLSM
        IFPWIDEP=3
      ENDIF
    ELSE
      IF (NFPINPHY == 4 .OR. NFPINPHY == 0) THEN
        IWSTDP=MWSTD4
        IWLSM=MWSTD4
        IFPWIDEP=1
      ELSE
        IWSTDP=MWSTD
        IWLSM=MWSTD
        IFPWIDEP=3
      ENDIF
    ENDIF
    IF (NFPINDYN == 4 .OR. NFPINDYN == 0) THEN
      IWSTD=MWSTD4
      IFPWIDE=1
    ELSE
      IWSTD=MWSTD
      IFPWIDE=3
    ENDIF
  ELSE
    IFPWIDEP=NFPWIDE
    IFPWIDE=NFPWIDE
  ENDIF
  IF (IFPWIDEP > NFPWIDE) THEN
    CALL ABOR1('FPOSHOR INTERNAL ERROR : IFPWIDEP > NFPWIDE')
  ENDIF
  IF (IFPWIDE > NFPWIDE) THEN
    CALL ABOR1('FPOSHOR INTERNAL ERROR : IFPWIDE > NFPWIDE')
  ENDIF

!       Dimensions, descriptors and allocations for buffer 1 : 
  IF (CDCONF == 'A'.OR.CDCONF == 'Z'.OR.CDCONF == 'E') THEN
!         Dimensions : 
    IFLDROW=NFPDYNB
    IFIELDS=KDYN
!         Descriptors :
    ALLOCATE(CLP(IFIELDS))
    ALLOCATE(CLD(IFIELDS))
    ALLOCATE(LL3D(IFIELDS))
    ALLOCATE(IDER(IFIELDS))
    ISPA2=NGT0FPB-NGT03FP
    ISPA3=NSPAFP-ISPA2
    ISPD =NSPDFP
    IAUX3=NAUX3FP
!         fields are stored in the following order :
!         ISPA3 ISPD ISPA2 IAUX3 IAUX2
!         Search for "derivatives" :
    IDER(:)=1
    IF (ISPA3+ISPD > IFIELDS.OR.ISPA3 < 0) THEN
      CALL ABOR1('FPOSHOR : INTERNAL ERROR ON ISPA3/ISPD')
    ELSE
      IDER(ISPA3+1:ISPA3+ISPD)=NFPDOM
    ENDIF
    DO JFLD=1,IFIELDS
      IF ((JFLD <= ISPA3+ISPD).OR.&
       &(JFLD > ISPA3+ISPD+ISPA2.AND.&
       &JFLD <= ISPA3+ISPD+ISPA2+IAUX3)) THEN
!             3D field
        LL3D(JFLD)=.TRUE.
        CLD(JFLD)=CNAM3DS(NFLDFPD(JFLD))
      ELSE
!             2D field
        LL3D(JFLD)=.FALSE.
        CLP(JFLD)=CNAM2DS(NFLDFPD(JFLD))
      ENDIF
    ENDDO
  ELSE
!         Dimensions : 
    IFLDROW=NFPPHYB
    IFIELDS=KPHY
!         Descriptors :
    ALLOCATE(LL3D(IFIELDS))
    ALLOCATE(IDER(IFIELDS))
    LL3D(:)=.FALSE.
    IDER(:)=1
    ALLOCATE(CLP(IFIELDS))
    ALLOCATE(CLD(IFIELDS))
    DO JFLD=1,IFIELDS
      IF (NPHYFPB > 0.AND.JFLD <= NPHYFPB) THEN
        CLP(JFLD)=CNAMPDS(NFLDFPP(JFLD))
      ELSEIF (NCFUFPB > 0.AND.&
       &JFLD > NPHYFPB.AND.JFLD <= NPHYFPB+NCFUFPB) THEN
        CLP(JFLD)=CNAMCDS(NFLDFPP(JFLD))
      ELSEIF (NXFUFPB > 0.AND.JFLD > NPHYFPB+NCFUFPB) THEN
        CLP(JFLD)=CNAMXDS(NFLDFPP(JFLD))
      ENDIF
    ENDDO
  ENDIF
!       Allocations : 
  ALLOCATE(ZROW(NFPROMAL,IFLDROW))
  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'ZROW     ',SIZE(ZROW),SHAPE(ZROW)
  ENDIF
  ALLOCATE(LLCLI (IFIELDS))
  ALLOCATE(LLNIL (IFIELDS))
  ALLOCATE(LLINT (IFIELDS))
  ALLOCATE(IHINTS(IFIELDS))

!       Allocations & dimensions for buffer 2
  LLBUF2=CDCONF /= 'A'.AND.NFPVT0 > 0
  IF (LLBUF2) THEN
    ALLOCATE(ZAUX(NFPROMAL,NFPVT0))
    IF (LALLOPR) THEN
      WRITE(NULOUT,9990) 'ZAUX     ',SIZE(ZAUX),SHAPE(ZAUX)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2. LOOP ON SUBROWS OF EACH PP. PACKET
!           ----------------------------------

DO JBSR=1,NFPBSR(KPCT)

  IFPCT=NFPSTAP(KPCT)+JBSR
  IST =NFPINT(IFPCT,1)
  IEND=NFPINT(IFPCT,2)

!        2.1 READ WEIGHTS AND INDEXES 

  IF (NWFPOS > 0) THEN

    CALL SC2RDG(NFPROMAL,IFPCT,NWFPOS,NIOFPW,1,WFPBUF,NLENWFPBL,&
     &NSTAWFPB(IFPCT),1,LIOFPW,IST,IEND,NPCKFFPW,NEXPBFPW,ZWFP)

    IF (MILA > 0) THEN
      DO JFP=IST,IEND
        ILA(JFP)=INT(ZWFP(JFP,MILA))
      ENDDO
    ENDIF
    IF (MILON > 0) THEN
      DO JFP=IST,IEND
        ILON (JFP)=INT(ZWFP(JFP,MILON))
      ENDDO
    ENDIF
    IF (MILOS > 0) THEN
      DO JFP=IST,IEND
        ILOS (JFP)=INT(ZWFP(JFP,MILOS))
      ENDDO
    ENDIF
    IF (MILONN > 0) THEN
      DO JFP=IST,IEND
        ILONN(JFP)=INT(ZWFP(JFP,MILONN))
      ENDDO
    ENDIF
    IF (MILOSS > 0) THEN
      DO JFP=IST,IEND
        ILOSS(JFP)=INT(ZWFP(JFP,MILOSS))
      ENDDO
    ENDIF
    IF (MBOX > 0) THEN
      DO JFP=IST,IEND
        IBOX(JFP)=INT(ZWFP(JFP,MBOX))
      ENDDO
    ENDIF

    IF (MWIC > 0) THEN
      DO JFP=IST,IEND
        ICLAC(JFP)=INT(ZWFP(JFP,MWIC))
      ENDDO
    ENDIF
  ENDIF

!        2.2 READ OUTPUT GEOMETRY AND CLIMATOLOGY

  IF (NRFPOS > 0) THEN

    CALL SC2RDG(NFPROMAL,IFPCT,NRFPOS,NIOFPR,1,RFPBUF,NLENRFPBL,&
     &NSTARFPB(IFPCT),1,LIOFPR,IST,IEND,NPCKFFPR,NEXPBFPR,ZRFP)

    IF (MFPGMO > 0) THEN
      DO JFP=IST,IEND
        Z1SGM2(JFP)=_ONE_/(ZRFP(JFP,MFPGMO)**2)
      ENDDO
    ENDIF
    IF (MFPGNXO > 0.AND.MFPGNYO > 0) THEN
      DO JFP=IST,IEND
        ZNORDM(JFP)=ZRFP(JFP,MFPGNYO)
        ZNORDL(JFP)=ZRFP(JFP,MFPGNXO)
      ENDDO
    ENDIF

  ENDIF

!        2.3 COMPUTE OUTPUT POINTS

!        2.3.1 INTERPOLATIONS FOR FIELDS OF AUXILARY BUFFER

  IF (LLBUF2) THEN

    CALL FPSCAW(NFRSTLOFF,&
     &LMESSP,NPROMA,NFPROMAL,IST,IEND,KDGSA,KDGEN,&
     &IDIM1N,IDIM1X,IDIM2N,IDIM2X,&
     &NDLUN,NDLUX,NDGUN,NDGUX,&
     &NFPVT0,KSTALAT,NFPEXT,KBUFP2,NFPWIDE,KGL1,&
     &ILONN,ILON,ILOS,ILOSS,ILA,IL2,IFPCT)

    CALL FPSURF(IST,IEND,NFPROMAL,ZAUX,NFPVT0,NFPVT0,ZRFP,NRFPOS,&
     &KAFPB,ZWFP(1,IWSTD),ZWFP(1,IWLSM),ZWFP(1,IWSTDP),PBUF2,IL2,ICLAC,&
     &NFPVT0,IFLDSIZB,IFPWIDEP,IFPWIDE)

  ENDIF


!        2.3.2 INTERPOLATIONS FOR FIELDS OF FPBUF1.

  CALL FPSCAW(NFRSTLOFF,&
   &LMESSP,NPROMA,NFPROMAL,IST,IEND,KDGSA,KDGEN,&
   &IDIM1N,IDIM1X,IDIM2N,IDIM2X,&
   &NDLUN,NDLUX,NDGUN,NDGUX,&
   &KFLDFPB,KSTALAT,NFPEXT,KBUFP1,NFPWIDE,KGL1,&
   &ILONN,ILON,ILOS,ILOSS,ILA,IL1,IFPCT)

  IF (CDCONF == 'A'.OR.CDCONF == 'Z'.OR.CDCONF == 'E') THEN

    IF (LFPOSHOR) THEN

!           Interpolate fields :  
      CALL FPINTDYN(IFIELDS,KAFPB,IST,IEND,ZROW,ZWFP(1,IWSTD),&
       &PBUF1,IL1,IFLDROW,NFPROMAL,KFLDFPB,IFLDSIZB,IBOX,IFPWIDE,&
       &LL3D,CLD,CLP,IDER)

!           Corrections afer interpolations : 
      CALL FPCORDYN(IFIELDS,IST,IEND,ZROW,IFLDROW,NFPROMAL,LL3D,CLD,CLP)

!           Go to output geometry : 
      CALL FPGEO(IST,IEND,NFPROMAL,ZNORDL,ZNORDM,Z1SGM2,&
       &IFIELDS,ZROW,IFLDROW,CDCONF,LL3D,CLP,CLD)

    ELSE

!           Sampling on all fields : 
      LLCLI(:)=.FALSE.
      LLINT(:)=.FALSE.
      CALL FPSAMPL(IFIELDS,IFLDROW,IST,IEND,NFPROMAL,IFLDSIZB,&
       &KAFPB,KFLDFPB,PBUF1,ZROW,ZWFP(1,IWSTD),IL1,IFPWIDE,LLCLI,LLINT)

    ENDIF

    IF (CDCONF == 'Z'.OR.CDCONF == 'E') THEN
!           Pbl displacement before lagged vertical pp.
      IF (LMPHYS.OR.LEPHYS) THEN
        IF (NFPCLI == 0) THEN
          CALL FPVERT(CDCONF,IST,IEND,IFPCT,ZAUX(1,MATS0),&
           &ZAUX(1,MATSI),ZDUMM,ZROW)
        ELSE
          CALL FPVERT(CDCONF,IST,IEND,IFPCT,ZAUX(1,MATS0),&
           &ZAUX(1,MATSI),ZRFP(1,MFPFISO),ZROW)
        ENDIF
      ELSE
        IF (NFPCLI == 0) THEN
          CALL FPVERT(CDCONF,IST,IEND,IFPCT,ZDUMM,ZDUMM,ZDUMM,ZROW)
        ELSE
          CALL FPVERT(CDCONF,IST,IEND,IFPCT,ZDUMM,ZDUMM,ZRFP(1,MFPFISO),ZROW)
        ENDIF
      ENDIF
    ELSE
!           Write out results
      CALL SC2WRG(NFPROMAL,IFPCT,IFLDROW,NIOFPD,1,GDFPBUF,&
       &NLENDFPBL,NSTADFPB(IFPCT),1,LIOFPD,IST,IEND,NPCKFFPD,&
       &NEXPBFPD,ZROW)
    ENDIF

  ELSE

    LLCLI (:)=.FALSE.
    LLNIL (:)=.FALSE.
    LLINT (:)=.FALSE.
    IHINTS(:)=0

!         Overwrite constant fields with climatology : 
    IF (NFPCLI > 0) THEN
      CALL FPCLIPHY(IFIELDS,IST,IEND,ZROW,IFLDROW,NFPROMAL,LLCLI,&
       &ZRFP,NRFPOS,CLP)
    ENDIF

!         Compute pronostic fields : 
    IF (LFPOSHOR) THEN
!           Compute fields that cannot be interpolated : 
      CALL FPNILPHY(IFIELDS,IST,IEND,ZROW,IFLDROW,NFPROMAL,LLNIL,&
       &ZAUX,NFPVT0,CLP,NFPINPHY)
!           Interpolate fields :  
      CALL FPINTPHY(IFIELDS,KAFPB,IST,IEND,ZROW,ZWFP(1,IWSTDP),&
       &ZWFP(1,IWLSM),PBUF1,IL1,IFLDROW,NFPROMAL,KFLDFPB,IFLDSIZB,&
       &IFPWIDEP,LLCLI,LLNIL,LLINT,CLP)
    ELSE
!           Sampling : 
      CALL FPSAMPL(IFIELDS,IFLDROW,IST,IEND,NFPROMAL,IFLDSIZB,&
       &KAFPB,KFLDFPB,PBUF1,ZROW,ZWFP(1,IWSTDP),IL1,IFPWIDEP,LLCLI,LLINT)
    ENDIF

!         Corrections after interpolations or climatology usage : 
    IF (LFPOSHOR.OR.NFPCLI > 0) THEN
      LLAUX=.TRUE.
      CALL FPCORPHY(IST,IEND,NFPROMAL,IFIELDS,IFLDROW,ZROW,NFPVT0,&
       &ZAUX,ICLAC,NRFPOS,ZRFP,CLP,LLAUX)
    ENDIF

!         Go to output geometry
    IF (LFPOSHOR) THEN
      CALL FPGEO(IST,IEND,NFPROMAL,ZNORDL,ZNORDM,Z1SGM2,&
       &IFIELDS,ZROW,IFLDROW,CDCONF,LL3D,CLP,CLD)
    ENDIF

!         Check that all fields have been computed once and only once : 
    DO JFLD=1,IFIELDS
      IF (LLCLI(JFLD)) THEN
        IHINTS(JFLD)=IHINTS(JFLD)+1
      ENDIF
      IF (LLNIL(JFLD)) THEN
        IHINTS(JFLD)=IHINTS(JFLD)+1
      ENDIF
      IF (LLINT(JFLD)) THEN
        IHINTS(JFLD)=IHINTS(JFLD)+1
      ENDIF
    ENDDO
    DO JFLD=1,IFIELDS
      IF (IHINTS(JFLD) /= 1) THEN
        CALL ABOR1('FPOSHOR : INTERNAL ERROR ON IHINTS')
      ENDIF
    ENDDO

!         Write out results
    CALL SC2WRG(NFPROMAL,IFPCT,IFLDROW,NIOFPP,1,GPFPBUF,&
     &NLENPFPBL,NSTAPFPB(IFPCT),1,LIOFPP,IST,IEND,NPCKFFPP,&
     &NEXPBFPP,ZROW)
    IF (LFPEZO.AND.LLBUF2) THEN
      CALL SC2WRG(NFPROMAL,IFPCT,NFPVT0,NIOFP2,1,GFPAUXBUF,&
       &NLENAUXFPBL,NSTAFPAUX(IFPCT),1,LIOFP2,IST,IEND,NPCKFFP2,&
       &NEXPBFP2,ZAUX)
    ENDIF

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       3. DEALLOCATIONS.
!           --------------

IF (LLBUF1) THEN
  DEALLOCATE(ZROW)
  IF (LALLOPR) THEN
    WRITE(NULOUT,9991) 'ZROW     '
  ENDIF
  DEALLOCATE(IHINTS)
  DEALLOCATE(LLNIL)
  DEALLOCATE(LLINT)
  DEALLOCATE(LLCLI)
  DEALLOCATE(LL3D)
  DEALLOCATE(IDER)
  DEALLOCATE(CLP)
  DEALLOCATE(CLD)
  IF (LLBUF2) THEN
    DEALLOCATE(ZAUX)
    IF (LALLOPR) THEN
      WRITE(NULOUT,9991) 'ZAUX     '
    ENDIF
  ENDIF
ENDIF

9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPOSHOR
