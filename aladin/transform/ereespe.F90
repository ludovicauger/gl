SUBROUTINE EREESPE(KFLSUR,KFLEV,PSPEC,PREEL)

!**** *EREESPE* -Direct transform to spectral harmonics

!     Purpose.
!     --------
!     Direct transform from grid-point to spectral space.

!**   Interface.
!     ----------
!        *CALL* *EREESPE(KFLSUR,KFLEV,PSPEC,PREEL)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                        (NFLEV for 3D fields, 1 for 2D fields)
!           PSPEC(KFLSUR,NSEFRE)       : spectral array (output)
!           PREEL(NGPTOT,KFLEV)        : grid point array (input)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                FFT99   - from ECLIB (see ECLIB documentation)
!                EZERO   - set a whole array to zero
!                EPRFIB0 - interface from gridpoint array to working array
!                EWKSPB  - interface from working array to spectral array

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-06
!        C. FISCHER : 98-01-07 add array ZBLOCKS
!        L. Gerard: 98-12-04 NPRTRW  ,NPRTRV, MYSETV
!        J. Jerman: 99-11-11 Merge of DM/SM version 
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDLSUR   ,NPROMA   ,&
            &NPROMAG  ,NSPEC2   ,NUMP     ,NGPBLKS ,NDGENG   ,&
            &NDLON    ,NDGSAG   ,NMSMAX   ,NDSUR1  ,NDLSM
USE YOMLAP   , ONLY : MYMS
USE YOMGT0B  , ONLY : NLENGT1B1,NSTAGT1B
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NFFTCR   ,NPRGPEW  ,NPRTRW   ,NPRTRV  ,LMESSP
USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ   ,NMENG    ,NLOENG
USE YOMFFT   , ONLY : NFFTW
USE YOMMP    , ONLY : MYSETV
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE    ,TRIGSG   ,NFAXG

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR


REAL_B :: PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFLEV)
REAL_B :: ZBLOCKS(NPROMA,KFLEV,NGPBLKS)
REAL_B :: ZREEL(NPROMAG*((KFLEV-1)/MIN(NPRGPEW,NPRTRV)+1))
REAL_B :: ZFFT(2*KFLEV,NDGLSUR)
REAL_B :: ZBUF(NLENGT1B1*2*KFLEV)
REAL_B :: ZBUF1(NLENGT1B1*2*KFLEV)
REAL_B :: ZIOBUF(1,NDGLG)
REAL_B :: ZWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: ZWORKE(NDGLSUR*NFFTW*NFFTCR)
INTEGER_M :: INUMLF(NPRTRV)
INTEGER_M :: IFLD(2,NPRTRV)
INTEGER_M :: IVAR(NPRTRV)
INTEGER_M :: IGTAGP(NDGSAG:NDGENG)
CHARACTER*1 CLCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCK, IBUFLEN, ICOLFLDS, ICOUNT, IENDROWL,&
             &IFC, IFIRST, IFLDPP, IKBEG, IKEND, ILAST, &
             &ILATFLDS, ILEN, ILENB, IM, IPTR, IREST, IROF, &
             &ISTROWL, IWORK, IWORKE, IZBUFLEN, JFLD, JK, &
             &JK1, JMLOC, JROCB, JGL, JFIE, JM, IMD, IGD 
INTEGER_M :: IJUMP,IFFIELDS
!     LOCAL LOGICAL SCALARS
LOGICAL :: LDIO, LLIO


INTERFACE
#include "sc2wrf.h"
#include "trltom.h"
#include "eupdspb.h"
#include "eprfib.h"
#include "eupdspb0.h"
#include "eprfib0.h"
END INTERFACE

!  Initialisation

IF (LMESSP) THEN
  IFFIELDS=((KFLEV-1)/MIN(NPRGPEW,NPRTRV)+1)
  IF( KFLEV == 1 )THEN
    DO JROCB=1,NPRTRV-1
      INUMLF(JROCB)=0
    ENDDO
    INUMLF(NPRTRV)=1
  ELSE
    IFLDPP=KFLEV/NPRTRV
    IREST=KFLEV-IFLDPP*NPRTRV
    DO JROCB=1,NPRTRV
      IF( JROCB <= IREST )THEN
        INUMLF(JROCB)=IFLDPP+1
      ELSE
        INUMLF(JROCB)=IFLDPP
      ENDIF
    ENDDO
  ENDIF
  IPTR=1
  DO JROCB=1,NPRTRV
    IFLD(1,JROCB)=IPTR
    IFLD(2,JROCB)=IPTR+INUMLF(JROCB)-1
    IPTR=IPTR+INUMLF(JROCB)
    IVAR(JROCB)=1
  ENDDO
  ILATFLDS=INUMLF(MYSETV)
  ICOLFLDS=KFLEV
  IWORK=NDLSUR*NFFTW*NFFTCR
  ISTROWL=1
  IENDROWL=NDGLL
  IZBUFLEN=NLENGT1B1*2*KFLEV
  IWORKE=NDGLSUR*NFFTW*NFFTCR
ELSE
  IROF=1
  DO JGL=NDGSAG,NDGENG
    IGTAGP(JGL)=IROF
    IROF=IROF+NDLON+NDSUR1
  ENDDO
ENDIF

!  Transpose grid column data to longitudinal data for the FFT

IF (LMESSP) THEN
  IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*((NGPTOT-1)/NPROMA+1))
ENDIF

!     Transform from (ngptot,.) format to (nproma,.,ngpblks) format

IF (LMESSP) THEN
!$OMP PARALLEL DO PRIVATE(JFLD,IROF,JK,IBLOCK,IKBEG,IKEND,ICOUNT,JK1)
  DO JFLD=1,KFLEV
    IROF=0
    DO JK=1,NGPTOT,NPROMA
      IBLOCK=(JK-1)/NPROMA+1
      IKBEG =  JK
      IKEND=MIN(NGPTOT,JK+NPROMA-1)
      ICOUNT=0
      DO JK1=IKBEG,IKEND
        IROF=IROF+1
        ICOUNT=ICOUNT+1
        ZBLOCKS(ICOUNT,JFLD,IBLOCK)=PREEL(IROF,JFLD)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL TRGTOL(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1,IFFIELDS)
ENDIF

!     ------------------------------------------------------------------

!*             DIRECT FOURIER TRANSFORM ZONALLY
!              ---------------------------------

IF (LMESSP) THEN
  CALL FTDIR(ISTROWL,IENDROWL,ZREEL,ZWORK,IWORK,ILATFLDS,IFFIELDS)
ELSE
  DO JGL=1,NDGLG
    CALL FFT99(PREEL(1+IGTAGP(JGL),1),ZWORK,TRIGSG(1,JGL),&
     &NFAXG(1,JGL),1,NBDYSZ,NLOENG(JGL),KFLEV,-1)
  ENDDO
! RESET TO 0 OUTSIDE TRUNCATION.
  DO JGL=1,NDGLG
    DO JFIE=1,KFLEV
      DO JM=2*(NMENG(JGL)+1)+1,NDLSM
        PREEL(JM+IGTAGP(JGL),JFIE)=_ZERO_
      ENDDO
    ENDDO
  ENDDO  
ENDIF


!     ------------------------------------------------------------------
!     Transfer Fourier data from zreel to zbuf

IF (LMESSP) THEN
  LLIO=.FALSE.
  ILENB=1
  CLCONF='A'
  CALL SC2WRF(LLIO,CLCONF,ISTROWL,IENDROWL,NSTAGT1B,ILENB,&
              &ILATFLDS,ZREEL,ZBUF1,IZBUFLEN,IFFIELDS)
ENDIF


!     Transpose Fourier space from partitioning over latitudes to
!     partitioning over wave numbers
IF (LMESSP) THEN
  IF( NPRTRW > 1 )THEN
    CALL TRLTOM(ZBUF,ZBUF1,IZBUFLEN,NSTAGT1B,ILATFLDS*2)
  ELSE
    DO JK=1,NLENGT1B1*2*KFLEV
      ZBUF(JK)=ZBUF1(JK)
    ENDDO
  ENDIF
ENDIF


!*             DIRECT FOURIER TRANSFORM MERIDIONALLY
!              --------------------------------------

!*             SET TO ZERO THE LOCAL ARRAYS FOR THE MERIDIONAL FFT

IF (LMESSP) THEN
  ILEN=NDGLSUR*KFLEV*2
ENDIF


!*             INTERFACE BETWEEN GRID POINT ARRAY AND WORKING ARRAY


!     IMD=2*IM1,BECAUSE IN EPRFIB0 THE GRID-POINT ARRAY STARTS AT ZERO

IF (LMESSP) THEN
  DO JMLOC=1,NUMP
    IM = MYMS(JMLOC)
    ZFFT(1:2*KFLEV,1:NDGLSUR)=_ZERO_
    LDIO=.FALSE.
    CALL EPRFIB(LDIO,ILATFLDS,NSTAGT1B,ILENB,IM,JMLOC,ZFFT,ZBUF,ZIOBUF)
    IFC=2*ILATFLDS
    CALL EFDIR(IM,IFC,ZFFT,2*KFLEV,ZWORKE,IWORKE)
    IFIRST=1
    ILAST=ILATFLDS
    CALL EUPDSPB(IM,IFIRST,ILAST,ZFFT,1,2*KFLEV,PSPEC)
  ENDDO
ELSE
  DO JM=0,NMSMAX
    ZFFT(1:2*KFLEV,1:NDGLSUR)=_ZERO_
    IMD=2*JM
    IGD=1
    CALL EPRFIB0(KFLEV,JM,PREEL,ZFFT,IGTAGP)
    IJUMP=1
    CALL FFT99(ZFFT,ZWORKE,TRIGSE,NFAXE,KFLEV*2,IJUMP,NDGLG,KFLEV*2,-1)
    CALL EUPDSPB0(JM,1,KFLEV,ZFFT,PSPEC)
  ENDDO
ENDIF

RETURN
END SUBROUTINE EREESPE
