SUBROUTINE CHK923(KNUM)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NLOEN
USE YOMCLI   , ONLY : SVEG

#ifdef DOC
!**** *CHK923*

!     PURPOSE
!     -------

!     This routine checks climatological fields on unit KNUM.

!**   INTERFACE
!     ---------

!     CALL CHK923(KNUM) (called by INCLI4 or INCLI5 or INCLI6)

!     METHOD
!     ------

!     EXTERNALS
!     ---------

!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN
!     ABOR1

!     AUTHORS
!     -------

!     D. Giard 97-03-13

!     MODIFICATIONS
!     -------------
!     D. Giard 97-10-16 SURFZ0VEG.FOIS.G already in clim. ARPEGE files
!     D. Giard 97-11-21 SURFEPAI.SOL.MAX in ARPEGE files
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'.
!     D. Giard 98-08-24 suppression of pole points (no pole written on files).
!     D. Giard 99-12-21 more surface types allowed
!     D. Giard 00-10-20 new name for bare-ground albedo
!                       albedo of vegetation

#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNUM


#ifdef DOC
! JPTYVE : number of land-use types, at least 3 :
!   1 -> sea , 2 -> ice , 3 -> desert or low vegetation
!    (forests are 4, lakes are 1 or 5)
! JPNFIX : number of fixed climatological fields to check
! JPNCLI : number of monthly climatological fields (relaxation values)
! JPNVAR : number of monthly climatological fields (surface characteristics)
#endif

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPNCLI
INTEGER_M :: JPNFIX
INTEGER_M :: JPNTOT
INTEGER_M :: JPNVAR
INTEGER_M :: JPTYVE

PARAMETER(JPTYVE=5,JPNFIX=9,JPNCLI=7,JPNVAR=8)
PARAMETER(JPNTOT=JPNFIX+JPNCLI+JPNVAR)

!#include "yomleg.h"

REAL_B :: ZRES(NDGL*NDLON,JPNTOT),ZS(JPNTOT,JPTYVE,4)
INTEGER_M :: IPTS(JPTYVE)
CHARACTER CLPREF(JPNTOT)*4,CLSUFF(JPNTOT)*12

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, INIV, IPT, IREP, IV, IVG, IVX, J, JF, JJ, JS, JT

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOSP

!     LOCAL REAL SCALARS
REAL_B :: ZEPS, ZLND

!     CHARACTER CLNOMC*16,CLNOMF*10

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------

DO JT=1,JPTYVE
  IPTS(JT)=0
  DO J=1,JPNTOT
    ZS(J,JT,1)=+1.E+10_JPRB
    ZS(J,JT,2)=-1.E+10_JPRB
    ZS(J,JT,3)=_ZERO_
    ZS(J,JT,4)=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!     2. READ ARPEGE FIELDS.
!        -------------------

!     IARI=0
!     IARP=8
!     IMES=1
!     CLNOMF='Const.Clim'
!     CLNOMC='Const.Clim.Surfa'
!     LLIMST=.TRUE.

!     IINF=-1
!     ZEPS=1.E-10
!     LLPOLE=.TRUE. 

IREP=0
INIV=0
LLCOSP=.FALSE.

!     CALL FAITOU(IREP,KNUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,
!    &            IMES,IARP,IARI,CLNOMC)
!     CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
!    &           NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
!    &           NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)

DO J=0,JPNTOT
  CLPREF(J)='SURF'
ENDDO
DO J=2,4,2
  CLPREF(JPNFIX+J  )='PROF'
  CLPREF(JPNFIX+J+1)='RELA'
ENDDO
! computed by INCLI1
CLSUFF(1)='PROP.TERRE  '
! computed by INCLI2
CLSUFF(2)='IND.VEG.DOMI'
CLSUFF(3)='ALBEDO.SOLNU'
! old CLSUFF(3)='ALBEDO.COMPL'
CLSUFF(4)='EMISSIVITE  '
CLSUFF(5)='EPAI.SOL.MAX'
CLSUFF(6)='PROP.ARGILE '
CLSUFF(7)='PROP.SABLE  '
CLSUFF(8)='PROP.VEG.MAX'
CLSUFF(9)='EPAIS.SOL   '
! computed by INCLI3
CLSUFF(JPNFIX+1)='TEMPERATURE '
CLSUFF(JPNFIX+2)='TEMPERATURE '
CLSUFF(JPNFIX+3)='TEMPERATURE '
CLSUFF(JPNFIX+4)='PROP.RMAX.EA'
CLSUFF(JPNFIX+5)='PROP.RMAX.EA'
CLSUFF(JPNFIX+6)='PROP.RMAX.EA'
CLSUFF(JPNFIX+7)='RESERV.NEIGE'
! computed by INCLI4
CLSUFF(JPNFIX+JPNCLI+1)='PROP.VEGETAT'
CLSUFF(JPNFIX+JPNCLI+2)='Z0.FOIS.G   '
CLSUFF(JPNFIX+JPNCLI+3)='ALBEDO      '
CLSUFF(JPNFIX+JPNCLI+4)='IND.FOLIAIRE'
CLSUFF(JPNFIX+JPNCLI+5)='RESI.STO.MIN'
CLSUFF(JPNFIX+JPNCLI+6)='GZ0.THERM   '
CLSUFF(JPNFIX+JPNCLI+7)='Z0VEG.FOIS.G'
CLSUFF(JPNFIX+JPNCLI+8)='ALBEDO.VEG  '

DO J=1,JPNTOT
  CALL FACILE(IREP,KNUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
ENDDO

!     ------------------------------------------------------------------

!     3. CHECK FIELDS.
!     ----------------

IVX= 8
IVG= JPNFIX+JPNCLI+1
ZEPS= 1.E-10_JPRB

I=0
DO JJ=1,NDGL
  DO J=1,NLOEN(JJ)
    I=I+1
    IV=NINT(ZRES(I,2))
!  fraction of vegetation over land
    IF (IV > 2) THEN
      ZLND=MAX(ZEPS,ZRES(I,1))
      ZRES(I,IVX)=MIN(_ONE_,ZRES(I,IVX)/ZLND)
      ZRES(I,IVG)=MIN(_ONE_,ZRES(I,IVG)/ZLND)
    ENDIF
!  loop over land use type
    DO JT=1,JPTYVE
      IF (IV == JT) THEN
        IPTS(JT)=IPTS(JT)+1
!C loop over fields
        DO JF=3,JPNTOT
          ZS(JF,JT,1)= MIN(ZS(JF,JT,1),ZRES(I,JF))
          ZS(JF,JT,2)= MAX(ZS(JF,JT,2),ZRES(I,JF))
          ZS(JF,JT,3)= ZS(JF,JT,3) + ZRES(I,JF)
          ZS(JF,JT,4)= ZS(JF,JT,4) + ZRES(I,JF)**2
        ENDDO
!C  fraction of desert
        IF (ZRES(I,JPNFIX+JPNCLI+1) < SVEG)ZS(2,JT,3)=ZS(2,JT,3)+_ONE_
      ENDIF
    ENDDO
  ENDDO
ENDDO

IPT=0
DO JT=1,JPTYVE
  IPT=IPT+IPTS(JT)
  ZS(2,JT,3)= ZS(2,JT,3)/MAX(1,IPTS(JT))
  DO JF=3,JPNTOT
    ZS(JF,JT,3)= ZS(JF,JT,3)/MAX(1,IPTS(JT))
    ZS(JF,JT,4)=&
     &SQRT(MAX(_ZERO_,ZS(JF,JT,4)/MAX(1,IPTS(JT)) - ZS(JF,JT,3)**2 ))
  ENDDO
ENDDO
IPT=MAX(1,IPT)
IF (IPT /= I) CALL ABOR1(' CHK923 : UNKNOWN LAND USE TYPES !' )

!     ------------------------------------------------------------------

!     4. WRITE RESULTS.
!     -----------------

WRITE(NULOUT,FMT=411)
DO JT=1,JPTYVE
  WRITE(NULOUT,FMT=412) JT,IPTS(JT),IPT,ZS(2,JT,3)
  DO J=3,JPNTOT
    WRITE(NULOUT,FMT=413) CLPREF(J),CLSUFF(J),(ZS(J,JT,JS),JS=1,4)
  ENDDO
ENDDO

411 FORMAT(/,' NOUVELLE CONFIGURATION 923 ',/,&
       &' STATISTIQUES SUR LES CHARACTERISTIQUES DE SURFACE ')
412 FORMAT(//,' LAND USE TYPE :',I2,/,' nombre de points :',I6,'/',I6,&
       &' proportion de desert :',F5.2,/,&
       &'    champ ',10X,'min.',6X,'max.',6X,'moy.',6X,'ect ',3X)
413 FORMAT(1X,A4,A12,4G10.3)

!      CALL FAIRME(IREP,KNUM,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHK923
