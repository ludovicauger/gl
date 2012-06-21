SUBROUTINE CPCLIMI(KLA,KLON,KLONN,KLOS,KLOSS,&
                   &PFIELD,KL0,KFPRGP,KFIELDS,CDNAME)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,&
            &NDGENG   ,NDGENL   ,NDLON    ,NDGUNG   ,NDGUXG   ,&
            &NDLUNG   ,NDLUXG   ,NDGSAFPH ,NDGENFPH ,NPROMA
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
USE YOMDPHY  , ONLY : NGP
USE YOMPHYDS , ONLY : NFLDPTP
USE PTRGPD   , ONLY : MVFITM
USE YOMGPPB  , ONLY : GPPBUF
USE YOMAFN   , ONLY : CNLSM    ,CNST
USE YOMSC2   , ONLY : NFPWIDE
USE YOMMP    , ONLY : NFPSTA   ,NFPONL   ,NFPOFF   ,&
            &NFPEXT   ,NAFPB1   ,NFRSTLOFF,NFPCOMM  ,&
            &NFPPROCS ,NFPMPBUFSZ,NFPRPT  ,NFPSPT   ,&
            &NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,&
            &NFPCORE,&
            &MYFRSTACTLAT,MYLSTACTLAT

#ifdef DOC

!**** *CPCLIMI*  - STORES INPUT CLIMATOLOGY IN AN INTERPOLATION BUFFER.

!     PURPOSE.
!     --------
!        Extracts fields from buffer/workfile or array (for ex. land/sea mask),
!        then put them in an interpolation buffer.
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!        Points number 1 to 12 are used if 12 points interpolations.
!        Points number 1 to 4 are used if bilinear interpolations.
!        If distributed memory, computations are DM-local.

!**   INTERFACE.
!     ----------
!       *CALL* *CPCLIMI*

!        EXPLICIT ARGUMENTS
!        --------------------

!     INPUT:
!      KLA      : Latitude index of the point numbered 1
!                 (DM-local).
!      KLON     : Longitude index of the point numbered 7
!                 (DM-local).
!      KLONN    : Longitude index of the point numbered 13
!                 (DM-local).
!      KLOS     : Longitude index of the point numbered 9
!                 (DM-local).
!      KLOSS    : Longitude index of the point numbered 15
!                 (DM-local).
!      KFPRGP   : Number of output points.
!                 (DM-local).
!      KFIELDS  : Number of output fields.
!                 (DM-global).
!      CDNAME   : ARPEGE names of the fields to be interpolated.
!                 (DM-global).

!     OUTPUT:
!      PFIELD   : Output fields array containing interpolation buffer.
!                 (DM-local).
!      KL0      : Contains the position in the interpolation buffer of
!                 data concerning the points numbered 13,7,9 and 15.
!                 (DM-local).

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!         MIOBUFR, MIOSREC, SC2RDG, FPSCAW.
!         INIPEX, EXTMERB, EXTPOLB for SM code.
!         SLCOMM, SLEXTPOL for DM code.
!         Called by SUWFPBUF.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        K. YESSAD (MARCH 1997) after routine CPCLIMO.

!     MODIFICATIONS.
!     --------------
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of bugs and false comments.
!        K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!          relative to the halo.
!          - call to FPEXTPOL replaced by call to SLEXTPOL.
!          - call to FPREAD+FPWRIT replaced by call to SLCOMM.
!          - call to FPADD3P replaced by a simple memory transfer.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0, LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE, LLPOLE in 'CALL FPSCAW'.
!          - removal of LRPOLE in 'CALL INIPEX'. 
!        G.Mozdzynski 02-10-01: support for radiation on-demand comms

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


! * DUMMY:
INTEGER_M,INTENT(IN) :: KFPRGP,KFIELDS
INTEGER_M,INTENT(IN) :: KLA(KFPRGP)
INTEGER_M,INTENT(IN) :: KLON(KFPRGP)
INTEGER_M,INTENT(IN) :: KLONN(KFPRGP)
INTEGER_M,INTENT(IN) :: KLOS(KFPRGP)
INTEGER_M,INTENT(IN) :: KLOSS(KFPRGP)
CHARACTER*16,INTENT(IN) :: CDNAME(KFIELDS)
REAL_B,INTENT(OUT)      :: PFIELD(NAFPB1,KFIELDS)
INTEGER_M,INTENT(OUT)   :: KL0(KFPRGP,NFPWIDE+1)

! * LOCAL ARRAYS:
CHARACTER*39 CL
REAL_B,ALLOCATABLE :: ZGPP(:,:)
REAL_B,ALLOCATABLE :: ZFPBUFB1(:,:)
INTEGER_M,ALLOCATABLE :: ISTALAT(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM1N, IDIM1X, IDIM2N, IDIM2X,&
             &IEND, IERR, IDUM, &
             &IFLDPTP, IFLDX, IFPB1, IGL1, IGPTOT, &
             &IST, ISTAF, JAFPB1, &
             &JF, JFLD, JGLLOC, JKGLO, JROF

!     LOCAL LOGICAL SCALARS

!     LOCAL REAL SCALARS
REAL_B :: ZPARFP1


INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1. STORE MODEL FIELDS.
!           -------------------


!*         1.1.1 Preliminary initialisations, call FPSCAW to compute
!                array KL0.

IERR=0
IGPTOT=NGPTOT
IST=1
IFLDX=1

ALLOCATE(ISTALAT(NDGSAFPH:NDGENFPH))
DO JGLLOC=NDGSAFPH,NDGENFPH
  ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
ENDDO

IDIM1N=1-NDLON
IDIM1X=NDLON+NDLON
IDIM2N=NDGSAL-NFPWIDE
IDIM2X=NDGENL+NFPWIDE


CALL FPSCAW(NFRSTLOFF,&
 &NPROMA,KFPRGP,1,KFPRGP,NDGSAFPH,NDGENFPH,&
 &IDIM1N,IDIM1X,IDIM2N,IDIM2X,&
 &NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 &IFLDX,ISTALAT,NFPEXT,NFPWIDE,IGL1,&
 &KLONN,KLON,KLOS,KLOSS,KLA,KL0,1)

DO JFLD=1,KFIELDS

!*         1.1.2 Extract field then transfer useful data in an 
!                interpolation buffer. 

  ALLOCATE(ZFPBUFB1(NAFPB1,1))
  
  IF (CDNAME(JFLD) == CNLSM) THEN

!             * Land-sea mask:
    
    IFLDPTP=MVFITM
    ISTAF=0
    DO JF=1,NGP
      IF(NFLDPTP(JF) == IFLDPTP) ISTAF=JF
    ENDDO
    IF (ISTAF == 0) THEN
      CALL ABOR1(' CPCLIMI : CANNOT FIND INPUT LAND/SEA MASK !! ')
    ENDIF


    ALLOCATE(ZGPP(NPROMA,NGP))
    DO JKGLO=1,IGPTOT,NPROMA
      IEND=MIN(NPROMA,IGPTOT-JKGLO+1)
      CALL SC2RDG(GPPBUF,1,JKGLO,IST,IEND,ZGPP)
      DO JROF=IST,IEND
        ZFPBUFB1(NFPCORE(JROF+JKGLO-1),1)=ZGPP(JROF,NFLDPTP(ISTAF))
      ENDDO
    ENDDO

    ZPARFP1=_ONE_

    DEALLOCATE(ZGPP)
    
  ELSEIF (CDNAME(JFLD) == CNST) THEN

!             * Surface temperature (currently set to -999):

    DO JKGLO=1,IGPTOT,NPROMA
      IEND=MIN(NPROMA,IGPTOT-JKGLO+1)
      DO JROF=IST,IEND
        ZFPBUFB1(NFPCORE(JROF+JKGLO-1),1)=-999._JPRB
      ENDDO
    ENDDO
    
    ZPARFP1=_ONE_

  ELSE

!             * Unknown field -> abort:

    IERR=IERR+1
    CL=CDNAME(JFLD)//' IS UNKNOWN IN CPCLIMI'
    WRITE(NULOUT,*) CL
    CALL ABOR1('CPCLIMI: ABOR1 CALLED')
    
  ENDIF

!          1.1.3 Add 3 points, constitute the halo.

  IF (NPROC > 1) THEN
    CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,NFPRPT,&
     &NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,NFPCOMM,&
     &IDUM,IDUM,IDUM,&
     &IFLDX,.FALSE.,ZFPBUFB1)
  ENDIF

  CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,&
   &NDGLG,NDGSAG,NDGENG,NDGSAL,NDGENL,NLOENG,&
   &NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
   &IDUM,IDUM,IDUM,&
   &IFLDX,ZFPBUFB1,ZPARFP1)

!          1.1.4 Final memory transfer.

  DO JAFPB1=1,NAFPB1
    PFIELD(JAFPB1,JFLD)=ZFPBUFB1(JAFPB1,1)
  ENDDO

  DEALLOCATE(ZFPBUFB1)

!*         1.1.5 Signal event.

  WRITE(NULOUT,FMT='('' CPCLIMI : FIELD '',A16,&
   &'' STORED IN AN INTERPOLATION BUFFER '')') CDNAME(JFLD)

ENDDO

DEALLOCATE(ISTALAT)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPCLIMI
