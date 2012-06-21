SUBROUTINE FPMODPREC(KGP,PGPBUF,KFLDPTP)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NDGLG    ,NDGUXG   ,NDLUXG   ,NDGSAL    ,&
            &NPROMA   ,NGPBLKS  ,NDGENL  ,NDGSAG   ,NDGENG
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
USE YOMSC2   , ONLY : NFPWIDE
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,&
            &NFPSTA   ,NFPONL   ,NFPOFF   ,NFPEXT   ,NAFPB1   ,&
            &NFRSTLOFF,NPTRFLOFF,NFPCOMM  ,&
            &NFPPROCS ,NFPMPBUFSZ,NFPRPT  ,NFPSPT   ,&
            &NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,&
            &NFPCORE,&
            &MYFRSTACTLAT,MYLSTACTLAT
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

#ifdef DOC

!**** *FPMODPREC*  - MODIFY PRECIPITATION FIELDS FOR POST-PROCESSING

!     PURPOSE.
!     --------
!        To modify precipitation fields before horizontal post-processing.

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODPREC*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KGP,KIOGP,LDIOGP,KPCKF,KEXPB,KFLD 
!         are DM-global.
!        Variables PGPBUF,KLENGPB,KSTAGPB,KFLDPTP are DM-local.

!        INPUT:
!        KGP       - number of fields to modify
!        KFLDPTP   - array of field pointers for extraction

!        INPUT/OUTPUT:
!        PGPBUF    - memory buffer (used in case of no real IO)

!        IMPLICIT ARGUMENTS
!        --------------------
!        See above 'use yom...'.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      * Calls:
!      SC2RDG,SC2WRG if DM, EXTGPF,INCGPF if not DM.
!      SLCOMM,SLEXTPOL if DM, EXTMERB,EXTPOLB,INIPEX if not DM.
!      FPSCAW2,FPOLIS.
!      * Is called by FPMODCFU and FPMODXFU.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-08-06
!        K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        R. El Khatib 98-01-12 : Fullpos Aladin DM
!        R. El Khatib 98-02-06 : Several changes.
!        K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!          relative to the halo.
!          - call to FPEXTPOL replaced by call to SLEXTPOL.
!          - call to FPREAD+FPWRIT replaced by call to SLCOMM.
!          - call to FPADD3P replaced by a simple memory transfer.
!        R. El Khatib 98-07-24 : enable LSPLIT=.TRUE.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - INIPEX looses one argument.
!         - for SM INCR is now zero: of course ZREAL does not contain any
!           polar value and non polar values are stored in the elements
!           1 to NGPTOTG.
!        R. El Khatib 98-12-15 : cleanups
!    R. El Khatib : 99-12-28 remove poles rows
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!    G.Mozdzynski : 02-10-01 support for radiation on-demand comms
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



!     LOCAL INTEGER PARAMETERS

TYPE(gridpoint_buffer)  ,INTENT(INOUT)  :: PGPBUF
INTEGER_M,INTENT(IN)     :: KGP
INTEGER_M,INTENT(IN)     :: KFLDPTP(PGPBUF%IFIELDS)


INTEGER_M :: INBTOPG(NDGLG), INBBOTG(NDGLG)
INTEGER_M :: ILAT(NGPTOT), ILON(NGPTOT), ILOTOP(NGPTOT), ILOBOT(NGPTOT)
INTEGER_M :: IL0(NPROMA,0:2)
REAL_B :: ZLON(NGPTOT), ZWTOP(NGPTOT), ZWBOT(NGPTOT)
REAL_B :: ZPARFP1(KGP)
REAL_B :: ZGPP(NPROMA,PGPBUF%IFIELDS)
REAL_B :: ZDATAI(NAFPB1,KGP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB, IEND, IFLDPTP, IGLG, IGLO, ILEN, IPCT, IROF, IST, JF, JGL
INTEGER_M :: JKGLO, JLON, JROF, ILA0, ILA0G, ILA1, ILA1G, ILA2, ILA2G, ILO
INTEGER_M :: ILO1, ILO2, IROF0, IDUMARR(2)

!     LOCAL REAL SCALARS
REAL_B :: ZRATIO
REAL_B :: Z0, ZVAL0, ZVALE, ZVALN, ZVALNE, ZVALNW, ZVALS, ZVALSE, ZVALSW
REAL_B :: ZVALW, ZVALX


!     INBTOPG: number of neighbour points on top for each latitude (global array)
!     INBBOTG: number of neighbour points on bottom for each latitude(global array)  
!     ILOTOP : local longitude index of nearest top left point
!     ILOBOT : local longitude index of nearest bottom left point
!     IWTOP  : weight of nearest top left point
!     IWBOT  : weight of nearest bottom left point
!     ZLON   : (work array) longitude abcissa (real) 
!               of the current point on top (bottom) row 
!     ILAT   : current local latitude index
!     ILON   : current local longitude index

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1. FIND NEIGHBOUR POINTS
!           ---------------------

INBTOPG(1)=1
DO JGL=2,NDGLG
  IF (NLOENG(JGL-1) == NLOENG(JGL)) THEN
    INBTOPG(JGL)=1
  ELSE
    INBTOPG(JGL)=2
  ENDIF
ENDDO
DO JGL=1,NDGLG-1
  IF (NLOENG(JGL+1) == NLOENG(JGL)) THEN
    INBBOTG(JGL)=1
  ELSE
    INBBOTG(JGL)=2
  ENDIF
ENDDO
INBBOTG(NDGLG)=1

IB=MYSETB
IROF0=0
! Loop on all the local latitudes + the possible split ones
DO JGL=1,NDGENL
  IGLG=JGL+NFRSTLOFF ! global adressing for latitudes
  IGLO=JGL+NPTRFLOFF ! global adressing for NSTA, NONL... taking into account lat. splitting
  ILEN=NONL(IGLO,IB)
  IROF=IROF0
  DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
    IROF=IROF+1
    ILAT(IROF)=JGL
    ILON(IROF)=JLON
  ENDDO
  IROF=IROF0
  IF (INBTOPG(IGLG) == 1) THEN
    DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
      IROF=IROF+1
      ILOTOP(IROF)=JLON
      ZWTOP (IROF)=_ONE_
    ENDDO
  ELSE
    ZRATIO=REAL(NLOENG(MAX(IGLG-1,1)),JPRB)/REAL(NLOENG(IGLG),JPRB)
    DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
      IROF=IROF+1
      ZLON  (IROF)=REAL(JLON-1,JPRB)*ZRATIO + _ONE_
      ILOTOP(IROF)=INT(ZLON(IROF))
      ZWTOP (IROF)=_ONE_-(ZLON(IROF)-REAL(ILOTOP(IROF),JPRB))
    ENDDO
  ENDIF
  IROF=IROF0
  IF (INBBOTG(IGLG) == 1) THEN
    DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
      IROF=IROF+1
      ILOBOT(IROF)=JLON
      ZWBOT (IROF)=_ONE_
    ENDDO
  ELSE
    ZRATIO=REAL(NLOENG(MIN(IGLG+1,NDGLG)),JPRB)/REAL(NLOENG(IGLG),JPRB)
    DO JLON=NSTA(IGLO,IB),NSTA(IGLO,IB)+ILEN-1
      IROF=IROF+1
      ZLON  (IROF)=REAL(JLON-1,JPRB)*ZRATIO + _ONE_
      ILOBOT(IROF)=INT(ZLON(IROF))
      ZWBOT (IROF)=_ONE_-(ZLON(IROF)-REAL(ILOBOT(IROF),JPRB))
    ENDDO
  ENDIF
  IROF0=IROF0+ILEN
ENDDO

!     ------------------------------------------------------------------

!*       2. FIELD MODIFICATION.
!           -------------------

ZPARFP1(:)=_ONE_
IST=1
IPCT=1

!          *** Extraction by SC2RDG, then transfer data in a buffer ZDATAI.

DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JF=1,KGP
    IFLDPTP=KFLDPTP(JF)
    DO JROF=IST,IEND
      ZDATAI(NFPCORE(JROF+JKGLO-1),JF)=ZGPP(JROF,IFLDPTP)
    ENDDO
  ENDDO
ENDDO

!          *** Complete buffer for extra-longitudes and
!              compute halo (call to SLCOMM)
!              and extra-polar latitudes (call to SLEXTPOL).

IF (NPROC > 1) THEN
  CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,NFPRPT,NFPSPT,NFPSENDPOS,&
   &NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,NFPCOMM,&
   &IDUMARR,IDUMARR,IDUMARR,&
   &KGP,.FALSE.,ZDATAI)
ENDIF
CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,&
 &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
 &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
 &IDUMARR,IDUMARR,IDUMARR,&
 &KGP,ZDATAI,ZPARFP1)

!          *** Store modified field
!              then save ZGPP-data by SC2WRG.

DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

  DO JROF=IST,IEND
!         * Latitude of current row:
    ILA1=ILAT(JROF+JKGLO-1)
    ILA1G=ILAT(JROF+JKGLO-1)+NFRSTLOFF
!         * Latitude of southern row:
    ILA2G =ILA1G+1
    ILA2=MIN(MAX(ILA2G,1),NDGUXG)-NFRSTLOFF
!         * Latitude of northern row:
    ILA0G =ILA1G-1
    ILA0=MIN(MAX(ILA0G,1),NDGUXG)-NFRSTLOFF
!         * longitudes :
    ILO =MIN(MAX(ILOTOP(JROF+JKGLO-1),1),NDLUXG)-1
    ILO1=MIN(MAX(ILON(JROF+JKGLO-1),1),NDLUXG)-1
    ILO2=MIN(MAX(ILOBOT(JROF+JKGLO-1),1),NDLUXG)-1
    IL0(JROF,0)=NFPOFF(ILA0)+NFPEXT(ILO ,ILA0)
    IL0(JROF,1)=NFPOFF(ILA1)+NFPEXT(ILO1,ILA1)
    IL0(JROF,2)=NFPOFF(ILA2)+NFPEXT(ILO2,ILA2)
  ENDDO

  CALL SC2RDG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)

  DO JF=1,KGP
    IFLDPTP=KFLDPTP(JF)
    DO JROF=IST,IEND

      ZVAL0 =ZDATAI(IL0(JROF,1)+1,JF)
      ZVALE =ZDATAI(IL0(JROF,1)+2,JF)
      ZVALSW=ZDATAI(IL0(JROF,2)+1,JF)
      ZVALSE=ZDATAI(IL0(JROF,2)+2,JF)
      ZVALNW=ZDATAI(IL0(JROF,0)+1,JF)
      ZVALNE=ZDATAI(IL0(JROF,0)+2,JF)
      ZVALW =ZDATAI(IL0(JROF,1)  ,JF)

      ZVALS=(_ONE_-ZWBOT(JROF+JKGLO-1))*ZVALSE + ZWBOT(JROF+JKGLO-1)*ZVALSW
      ZVALN=(_ONE_-ZWTOP(JROF+JKGLO-1))*ZVALNE + ZWTOP(JROF+JKGLO-1)*ZVALNW

      ZVALX=MAX(ZVALN,ZVALS,ZVALW,ZVALE)
      Z0=MAX(_ZERO_,-SIGN(_ONE_,-ZVAL0))
      ZGPP(JROF,IFLDPTP) = Z0*ZVAL0 -(_ONE_-Z0)*ZVALX

    ENDDO
  ENDDO

  CALL SC2WRG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPMODPREC
