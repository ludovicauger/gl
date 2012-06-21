SUBROUTINE ESPEREE(KFLSUR,KFLEV,PSPEC,PREEL)

!**** *ESPEREE* -Inverse transform to Grid-point space

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *ESPEREE(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR                     : first dimension of PSPEC
!           KFLEV                      : number of levels to be transformed
!                                       (NFLEV for 3D fields and 1 for 2D)
!           PSPEC(KFLSUR,NSEFRE)       : spectral input array
!           PREEL(NGPTOT,KFLEV)        : grid point output array


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!              EZERO   - set a whole array to zero
!              ESPWKB  - interface from spectral array to working array
!              FFT99   - interface to FFT991 (see ECLIB documentation)
!              EASREB0 - interface from working array to gridpoint array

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
!        L. Gerard: 98-12-04  NPRTRW,NPRTRV, MYSETV
!        J. Jerman: 99-11-11  Merge of DM/SM version
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDLSUR   ,NPROMA   ,&
            &NPROMAG  ,NSPEC2   ,NUMP    ,NGPBLKS  ,LADER   ,&
            &NDGSAG   ,NDGENG   ,NDSUR1  ,NDLON    ,NMSMAX  ,&
            &NDLSM    
USE YOMLAP   , ONLY : MYMS
USE YOMGT0B  , ONLY : NLENGT0B1,NSTAGT0B
USE YEMDIM   , ONLY : NDGLSUR
USE YOMCT0   , ONLY : NFFTCR   ,NPRTRW   ,NPRTRV
USE YOMGEM   , ONLY : NGPTOT   ,NLOENG   ,NMENG    ,NBDYSZG  ,&
            &NBDYSZ
USE YOMFFT   , ONLY : NFFTW
USE YOMCT0   , ONLY : LMESSP
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE
USE YOMIOS   , ONLY : NIOFOU1  ,NUBLITB  ,NUBLITD
USE YOMMP    , ONLY : MYSETV
USE YEMFFT   , ONLY : TRIGSE   ,NFAXE    ,TRIGSG   ,NFAXG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFLSUR


REAL_B :: PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFLEV)
REAL_B :: ZBLOCKS(NPROMA,KFLEV,NGPBLKS)
REAL_B :: ZREEL(NPROMAG*((KFLEV-1)/NPRTRV+1))
REAL_B :: ZFFT(2*KFLEV,NDGLSUR)
REAL_B :: ZWORK(NDLSUR*NFFTW*NFFTCR)
REAL_B :: ZBUF(NLENGT0B1*2*KFLEV)
REAL_B :: ZBUF1(NLENGT0B1*2*KFLEV)
REAL_B :: ZWORKE(NDGLSUR*NFFTW*NFFTCR)
INTEGER_M :: INUMLF(NPRTRV)
INTEGER_M :: IFLD(2,NPRTRV)
INTEGER_M :: IVAR(NPRTRV)
INTEGER_M :: IGTAGP(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCK, IBUFLEN, ICOLFLDS, ICOUNT, IENDROW,&
             &IFLDPP, IFLDS, IFTM, IKBEG, IKEND, ILATFLDS, &
             &ILENB, IM, IPTR, IREST, IROF, ISTRIDE, ISTROW, &
             &IWORK, IZBUFLEN, JFLD, JK, JK1, JMLOC, JROCB, &
             &JGL, JM, IMD, IGD, ISL, IEL, JFIE, IFIRST
INTEGER_M :: IFFIELDS
INTEGER_M :: IJUMP
!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDERR, LLIO


INTERFACE
#include "sc2rdf.h"
#include "trmtol.h"
#include "eprfi1b.h"
#include "easreb.h"
#include "eprfi1b0.h"
END INTERFACE

IF (LMESSP) THEN
  IFFIELDS=(KFLEV-1)/NPRTRV+1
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
   ISTROW=1
   IENDROW=NDGLL
   IZBUFLEN=NLENGT0B1*2*KFLEV
ELSE
   IROF=1
   DO JGL=NDGSAG,NDGENG
      IGTAGP(JGL)=IROF
      IROF=IROF+NDLON+NDSUR1
   ENDDO
ENDIF

!     ------------------------------------------------------------------

!     INVERSE FOURIER TRANSFORM MERIDIONALLY
!     ----------------------------------------------

!*             SET TO ZERO THE LOCAL ARRAY FOR THE MERIDIONAL FFT


!*             INTERFACE BETWEEN THE SPECTRAL ARRAYS AND WORKING ARRAYS

IF (LMESSP) THEN
   IFTM=2
   DO JMLOC=1,NUMP      
      IM = MYMS(JMLOC)
      ZFFT(1:2*KFLEV,1:NDGLSUR)=_ZERO_

      CALL EPRFI1B(IM,ZFFT,1,2*KFLEV,PSPEC,1,KFLEV)

!          INVERSE MERIDIONAL FFT
      IJUMP=1 
      CALL FFT99(ZFFT,ZWORKE,TRIGSE,NFAXE,2*KFLEV,IJUMP,NDGLG,KFLEV*IFTM,1)

!          INTERFACE BETWEEN THE WORKING ARRAY AND THE GRID POINT ARRAY

      ILENB=2*KFLEV
      LLIO=.FALSE.
      IFLDS=KFLEV
      CALL EASREB(LLIO,IFLDS,NSTAGT0B,ILENB,IZBUFLEN,IM,JMLOC,ZFFT,1,2*KFLEV,ZBUF,ZBUF)
   ENDDO
!     TRANSPOSE FOURIER SPACE FROM PARTITIONING OVER WAVE NUMBERS
!     TO PARTITIONING OVER LATITUDES

   IF( NPRTRW > 1 )THEN
      CALL TRMTOL(ZBUF1,ZBUF,IZBUFLEN,NSTAGT0B,2*ILATFLDS)
   ELSE
    DO JK=1,NLENGT0B1*2*KFLEV
      ZBUF1(JK)=ZBUF(JK)
    ENDDO
   ENDIF

!     TRANSFER FOURIER DATA FROM ZBUF TO ZREEL

   LLIO=.FALSE.
   ILENB=1
   LLDERR=.FALSE.
   IF(LADER.AND.LLDERR) THEN
      ISTRIDE=NUBLITD
   ELSE
      ISTRIDE=NUBLITB
   ENDIF
   CALL SC2RDF(LLIO,ISTROW,IENDROW,ILATFLDS,NSTAGT0B,&
        &ILENB,NIOFOU1,ZBUF1,IZBUFLEN,ZREEL,ISTRIDE,IFFIELDS)

ELSE
   DO JM=0,NMSMAX

      ZFFT(1:KFLEV*2,1:NDGLSUR)=_ZERO_
      IFIRST=1
      CALL EPRFI1B0(JM,ZFFT,PSPEC,IFIRST,KFLEV)


!     INVERSE MERIDIONAL FFT
      IJUMP=1
      CALL FFT99(ZFFT,ZWORKE,TRIGSE,NFAXE,KFLEV*2,IJUMP,NDGLG,KFLEV*2,1)
      
!     INTERFACE BETWEEN THE WORKING ARRAY AND THE GRID POINT ARRAY


!    IMD=2*IM1, BECAUSE IN EASREB0 THE GRID-POINT ARRAY STARTS AT ZERO

      IMD=2*JM
      IGD=1
      CALL EASREB0(KFLEV,JM,PREEL,ZFFT,IGTAGP)
   ENDDO
   
!     RESET TO 0 OUTSIDE TRUNCATION.
!     ------------------------------------


   ISL=1
   IEL=NDGLG

   DO JGL=ISL,IEL
      DO JFIE=1,KFLEV
         DO JM=2*(NMENG(JGL)+1)+1,NDLSM
            PREEL(JM+IGTAGP(JGL),JFIE)=_ZERO_
         ENDDO
      ENDDO
   ENDDO
   DO JGL=ISL,IEL
      DO JFIE=1,KFLEV
         PREEL(0+IGTAGP(JGL),JFIE)=_ZERO_
      ENDDO
   ENDDO
ENDIF

!     ------------------------------------------------------------------

!     INVERSE FOURIER TRANSFORMS.
!     ---------------------------------

IF (LMESSP) THEN
   CALL FTINV(ISTROW,IENDROW,ZREEL,ZWORK,IWORK,ILATFLDS,IFFIELDS)
ELSE 
   DO JGL=ISL,IEL
      CALL FFT99(PREEL(1+IGTAGP(JGL),1),ZWORK,TRIGSG(1,JGL),&
           &NFAXG(1,JGL),1,NBDYSZG,NLOENG(JGL),KFLEV,1)
   ENDDO
ENDIF
!     TRANSPOSE THE LONGITUDINAL FFT DATA STRUCTURES TO GRID COLUMNS

IF (LMESSP) THEN
  IBUFLEN=MAX(NPROMAG*ILATFLDS,NPROMA*ICOLFLDS*((NGPTOT-1)/NPROMA+1))
  CALL TRLTOG(ZREEL,ZBLOCKS,ILATFLDS,ICOLFLDS,IBUFLEN,IVAR,IFLD,1,IFFIELDS)

!     Transform from (nproma,.,ngpblks) format to (ngptot,.) format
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
        PREEL(IROF,JFLD)=ZBLOCKS(ICOUNT,JFLD,IBLOCK)
      ENDDO
    ENDDO
  ENDDO
!$OMP END PARALLEL DO
ENDIF

RETURN
END SUBROUTINE ESPEREE
