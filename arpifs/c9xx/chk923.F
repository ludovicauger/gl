      SUBROUTINE CHK923(KNUM)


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

!     CALL CHK923(KNUM) (called by INCLI4 or INCLI5)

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
#endif
      IMPLICIT LOGICAL(L)
#ifdef DOC
! JPTYVE : number of land-use types, at least 2 : 1 -> sea or lake, 2 -> ice
! JPNFIX : number of fixed climatological fields to check
! JPNCLI : number of monthly climatological fields (relaxation values)
! JPNVAR : number of monthly climatological fields (surface characteristics)
#endif
      PARAMETER(JPTYVE=4,JPNFIX=8,JPNCLI=7,JPNVAR=6) 
      PARAMETER(JPNTOT=JPNFIX+JPNCLI+JPNVAR) 

!#include "yomleg.h"

      REAL ZRES((NDGL+2)*NDLON,0:JPNTOT),ZS(JPNTOT,JPTYVE,4)
      INTEGER IPTS(JPTYVE)
      CHARACTER CLPREF(0:JPNTOT)*4,CLSUFF(0:JPNTOT)*12
!     CHARACTER CLNOMC*16,CLNOMF*10

!     ------------------------------------------------------------------

!     1. SET INITIAL VALUES.
!        -------------------

      DO JT=1,JPTYVE
        IPTS(JT)=0
        DO J=1,JPNTOT 
          ZS(J,JT,1)=+1.E+10
          ZS(J,JT,2)=-1.E+10
          ZS(J,JT,3)=0.
          ZS(J,JT,4)=0.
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
!    s            IMES,IARP,IARI,CLNOMC)
!     CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
!    s           NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,
!    s           LRPOLE,NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)

      DO J=0,JPNTOT
        CLPREF(J)='SURF'
      ENDDO
      DO J=2,4,2
        CLPREF(JPNFIX+J  )='PROF'
        CLPREF(JPNFIX+J+1)='RELA'
      ENDDO
! computed by INCLI1
      CLSUFF(0)='PROP.TERRE  '
      CLSUFF(1)='Z0REL.FOIS.G'
! computed by INCLI2
      CLSUFF(2)='IND.VEG.DOMI'
      CLSUFF(3)='ALBEDO.COMPL'
      CLSUFF(4)='EMISSIVITE  '
      CLSUFF(5)='EPAIS.SOL   '
      CLSUFF(6)='PROP.ARGILE '
      CLSUFF(7)='PROP.SABLE  '
      CLSUFF(8)='PROP.VEG.MAX'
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

      DO J=0,JPNTOT
        CALL FACILE(IREP,KNUM,CLPREF(J),INIV,CLSUFF(J),ZRES(1,J),LLCOSP)
      ENDDO

!     ------------------------------------------------------------------

!     3. CHECK FIELDS.
!     ----------------

      IVX= 8
      IVG= JPNFIX+JPNCLI+1
      ZEPS= 1.E-10

      I=NLOEN(1)
      DO JJ=1,NDGL
        DO J=1,NLOEN(JJ)
          I=I+1
          IV=NINT(ZRES(I,2))
!  fraction of vegetation over land
          IF (IV.GT.2) THEN
            ZLND=MAX(ZEPS,ZRES(I,0))
            ZRES(I,IVX)=MIN(1.,ZRES(I,IVX)/ZLND)
            ZRES(I,IVG)=MIN(1.,ZRES(I,IVG)/ZLND)
          ENDIF
!  loop over land use type
          DO JT=1,JPTYVE
            IF (IV.EQ.JT) THEN
              IPTS(JT)=IPTS(JT)+1
!C loop over fields
              DO JF=3,JPNTOT
                ZS(JF,JT,1)= MIN(ZS(JF,JT,1),ZRES(I,JF))
                ZS(JF,JT,2)= MAX(ZS(JF,JT,2),ZRES(I,JF))
                ZS(JF,JT,3)= ZS(JF,JT,3) + ZRES(I,JF)
                ZS(JF,JT,4)= ZS(JF,JT,4) + ZRES(I,JF)**2
              ENDDO
!C  fraction of desert
              IF (ZRES(I,JPNFIX+JPNCLI+1).LT.SVEG) ZS(2,JT,3)=ZS(2,JT,
     &         3)+1.
!C  part of g*roughness length due to vegetation
              ZR=SQRT(MAX(0.,ZRES(I,JPNFIX+JPNCLI+2)**2 - ZRES(I,1)**2))
              ZS(1,JT,1)= MIN(ZS(1,JT,1),ZR)
              ZS(1,JT,2)= MAX(ZS(1,JT,2),ZR)
              ZS(1,JT,3)= ZS(1,JT,3) + ZR
              ZS(1,JT,4)= ZS(1,JT,4) + ZR**2
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      I=I-NLOEN(1)

      IPT=0
      DO JT=1,JPTYVE
        IPT=IPT+IPTS(JT)
        DO JF=1,JPNTOT
          ZS(JF,JT,3)= ZS(JF,JT,3)/MAX(1,IPTS(JT))
          ZS(JF,JT,4)= SQRT(MAX(0.,
     &     ZS(JF,JT,4)/MAX(1,IPTS(JT)) - ZS(JF,JT,3)**2 ))
        ENDDO
      ENDDO
      IPT=MAX(1,IPT)
      IF (IPT.NE.I) CALL ABOR1(' CHK923 : UNKNOWN LAND USE TYPES !' )

!     ------------------------------------------------------------------

!     4. WRITE RESULTS.
!     -----------------

      CLSUFF(1)='Z0VEG.FOIS.G'
      WRITE(NULOUT,FMT=411)
      DO JT=1,JPTYVE
        WRITE(NULOUT,FMT=412) JT,IPTS(JT),IPT,ZS(2,JT,3)
        WRITE(NULOUT,FMT=413) CLPREF(1),CLSUFF(1),(ZS(1,JT,JS),JS=1,4)
        DO J=3,JPNTOT
          WRITE(NULOUT,FMT=413) CLPREF(J),CLSUFF(J),(ZS(J,JT,JS),JS=1,4)
        ENDDO
      ENDDO

 411  FORMAT(/,' NOUVELLE CONFIGURATION 923 ',/,
     &       ' STATISTIQUES SUR LES CHARACTERISTIQUES DE SURFACE ')
 412  FORMAT(//,' LAND USE TYPE :',I2,/,' nombre de points :',I6,'/',I6,
     &       ' proportion de desert :',F5.2,/,
     &       '    champ ',10X,'min.',6X,'max.',6X,'moy.',6X,'ect ',3X)
 413  FORMAT(1X,A4,A12,4G10.3) 

!      CALL FAIRME(IREP,KNUM,'KEEP')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CHK923
