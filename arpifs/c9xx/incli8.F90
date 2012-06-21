SUBROUTINE INCLI8

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG     ,NDGSAG    ,NDGENG    ,NDLON    ,NFLEVG   ,NSMAX
USE YOMCT0   , ONLY : NQUAD
USE YOMLUN   , ONLY : NULOUT
USE YOMLEG   , ONLY : RMU
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,&
 & NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00  
USE YOMCLI   , ONLY : LIEEE    ,NPINT    ,NDATX    ,NDATY   

#ifdef DOC
!**** *INCLI8*

!     PURPOSE.
!     --------

!     Interpolation of the 3 coef of the profil of ozone
!     This routine read the tree coef a,b,c on a 2.5 climatological grid

!**   INTERFACE.
!     ----------

!     CALL INCLI8

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN

!     AUTHORS.
!     --------

!          Y.Bouteloup      29/03/2002

!     MODIFICATIONS.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

#endif

IMPLICIT NONE

!  Initial and interpolated datasets
REAL(KIND=JPRB),ALLOCATABLE :: ZA(:), ZB(:), ZC(:), ZLON(:), ZLAT(:)
!  ARPEGE fields
!  Geometry
REAL(KIND=JPRB) :: ZBO(NDGLG+1),ZLONG(NDGLG),ZMU(NDGLG*NDLON),ZSLA(NDGLG*NPINT)&
 & ,ZSLO(NDLON*NPINT,NDGLG),ZCLO(NDLON*NPINT,NDGLG)&
 & ,ZS(NDGLG*NDLON,3)  
CHARACTER :: CLNOMF*16,CLNOMC*16,CLFORM*12

INTEGER(KIND=JPIM) :: IARI, IARP, IINF, ILENE, ILEND, ICO, &
 & IMES, INIV, INUM, IOS, &
 & IREP, JJ, IFLD, INJQ, INIQ, ILENT  

LOGICAL :: LLCOSP, LLIMST, LLOP, LLOZ, LLPOLE

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "chien.intfb.h"
#include "geo923.intfb.h"
#include "inter1.intfb.h"

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------

!     1.1 Constants

IF (LHOOK) CALL DR_HOOK('INCLI8',0,ZHOOK_HANDLE)
ZEPS=1.E-6_JPRB

!     1.3 ARPEGE and data files

INUM=3
IMES=1
IARP=31
IREP=0
IARI=0
CLNOMF='Const.Clim'
LLIMST=.TRUE.

IINF=-1
LLPOLE=.TRUE.
LLCOSP=.FALSE.

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
ELSE
  CLFORM='FORMATTED'
ENDIF

!     1.4 Geometry

ICO=NPINT*NPINT
INJQ=NDGLG*NPINT
INIQ=NDLON*NPINT
ILENT=NDGLG*NDLON
ILEND=NDATX*NDATY
IFLD=1
ILENE=0
CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!     ------------------------------------------------------------------

!     2. CHECK REQUIRED FIELD.
!        ----------------------

!     2.1 Check datasets

!  input file
LLOZ=.FALSE.
LLOP=.FALSE.
IOS= 0
INQUIRE(FILE='abc_coef',IOSTAT=IOS,EXIST=LLOZ,OPENED=LLOP)
LLOZ= LLOZ .AND. (IOS == 0) .AND. .NOT.LLOP

!     2.2 Control and print

IF (.NOT.LLOZ) THEN
  CALL ABOR1(' INCLI8 : No input file !')
ENDIF

!     2.3 Open ARPEGE fields

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
 & IMES,IARP,IARI,CLNOMC)  
CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,&
 & NDGLG,NDLON,NLOENG,NMENG,RMU,NHTYP,NFLEVG,VP00,VALH,VBH,&
 & NQUAD,IINF,NDGSAG,NDGENG,ZEPS,LLPOLE,NULOUT)  
!IF (LLPOLE) CALL ABOR1(' CLIM. FILES MUST NOT HAVE POLES !')

!     ------------------------------------------------------------------

!     3. READ AND INTERPOLATE NEW FIELDS.
!        --------------------------------

!     3.1 a,b and c coef for ozone

ALLOCATE ( ZA(NDATX*NDATY) )
ALLOCATE ( ZB(NDATX*NDATY) )
ALLOCATE ( ZC(NDATX*NDATY) )
ALLOCATE ( ZLON(NDATX*NDATY) )
ALLOCATE ( ZLAT(NDATX*NDATY) )

!  Read

OPEN(UNIT=11,FILE='abc_coef',FORM=CLFORM)
IF (LIEEE) THEN
  CALL ABOR1(' LIEEE=.TRUE. : Not yet !')
ELSE
  DO JJ=1,NDATX*NDATY
    READ(11,*) ZLON(JJ),ZLAT(JJ),ZA(JJ),ZB(JJ),ZC(JJ)
  ENDDO
ENDIF
CLOSE(11)

CALL INTER1(NDGLG,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND,&
 & ICO,INJQ,INIQ,NLOENG(1),ILENT,ZS(1,1),ZA,ZSLA,ZSLO,ZCLO)  

CALL INTER1(NDGLG,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND,&
 & ICO,INJQ,INIQ,NLOENG(1),ILENT,ZS(1,2),ZB,ZSLA,ZSLO,ZCLO)  

CALL INTER1(NDGLG,NDLON,NDATY,NDATX,IFLD,NPINT,ILENE,ILEND,&
 & ICO,INJQ,INIQ,NLOENG(1),ILENT,ZS(1,3),ZC,ZSLA,ZSLO,ZCLO)  

!  Interpolate temperature with land-sea mask (12/4 points)

DEALLOCATE ( ZA )
DEALLOCATE ( ZB )
DEALLOCATE ( ZC )
DEALLOCATE ( ZLON )
DEALLOCATE ( ZLAT )

!     ------------------------------------------------------------------

!     5. WRITE.
!        ------

!     5.1 Ozone coef a,b and c

INIV=0
CALL FAIENC(IREP,INUM,'SURF',INIV,'A.OF.OZONE  ',ZS(1,1),LLCOSP)
CALL FAIENC(IREP,INUM,'SURF',INIV,'B.OF.OZONE  ',ZS(1,2),LLCOSP)
CALL FAIENC(IREP,INUM,'SURF',INIV,'C.OF.OZONE  ',ZS(1,3),LLCOSP)

!     5.3 Control and close ARPEGE file

CALL LFILAF(IREP,INUM,.TRUE.)
CALL FAIRME(IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INCLI8',1,ZHOOK_HANDLE)
END SUBROUTINE INCLI8
