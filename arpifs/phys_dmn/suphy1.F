      SUBROUTINE SUPHY1(KULOUT)

!**** *SUPHY1*   - Initialize common YOMPHY1 physics land surface
!                  constants

!     Purpose.
!     --------
!           Initialize YOMPHY1, the common that contains the parameters
!           for the land surface part of the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SUPHY1(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY1

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE

!     Author.
!     -------
!        J.-F. Geleyn .

!     Modifications.
!     --------------
!        Original : 90-9-1
!        Modified 91-02-28 by Michel Deque (Relaxation of deep soil values)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by M. Deque     : 94-10-19 4-layer soil temperature
!        Modified by D. Giard     : 94-10-07 Constants for ACSOL
!                                            Control keys : LIMC, LIMW
!        Modified by H. Douville : 95-01-13 Snow parameterization
!        Modified by D. Giard     : 95-03-09 Loop for SODELX modified
!                                   95-09-08 Constants for LSNV
!        Modified by P. Mercier   : 97-03-24 Ozone difusion + deposition
!        Modified by E. Bazile    : 97-05-05 C1 option vapour phase
!        Modified by J.M. Piriou : 97-02-26 soil inertia.
!        Modified by M. Deque     : 97-04-10 Sea-ice parameters
!        Modified by J.M. Piriou : 97-04-17 soil inertia default values.
!        Modified by D. Giard    : 97-11-13 defaults for veget. features
!        Modified by E. Bazile   : 97-12-08 Soil freezing.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMCST   , ONLY : RPI      ,RDAY     ,RG       ,RCS
      USE YOMDPHY  , ONLY : NCSS
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY1  , ONLY : GF3      ,GF4      ,TREF4    ,RCTVEG   ,
     &            RGL      ,SODELX   ,GCZ0H    ,ALBGLA   ,ALBMAX   ,
     &            ALBMER   ,ALBMIN   ,ALCRIN   ,ALRCN1   ,ALRCN2   ,
     &            EA       ,EC2REF   ,EMCRIN   ,EMMGLA   ,EMMMER   ,
     &            EWFC     ,EWWILT   ,GA       ,GC1      ,GC1S1    ,
     &            GC1S2    ,GC1S3    ,GC1S4    ,GC1Y1    ,GTSVAP   ,
     &            GVEGMX   ,GLAIMX   ,GNEIMX   ,GWPIMX   ,GCGEL    ,
     &            GC2      ,GC2REF   ,GC3      ,GC31     ,GC32     ,
     &            GCONV    ,GF1      ,GWFC     ,GWLEX    ,GWLMX    ,
     &            GWWILT   ,G1B      ,G1CGSAT  ,G1C1SAT  ,G1P      ,
     &            G1WSAT   ,G2B      ,G2CGSAT  ,G2C1SAT  ,G2P      ,
     &            G2WSAT   ,G3CGSAT  ,GSNC1    ,GSNC2    ,HSOL     ,
     &            HSOLIWR  ,HSOLIT0  ,OMTPRO   ,OMWPRO   ,RC1MAX   ,
     &            RCTGLA   ,RCGMAX   ,RD1      ,RD2GLA   ,RD2MER   ,
     &            RHOMAX   ,RHOMIN   ,RSMAX    ,RTINER   ,RZ0GLA   ,
     &            RZ0MER   ,RZHGLA   ,RZHMER   ,TMERGL   ,TOEXP    ,
     &            TOLIN    ,WCRIN    ,WCRINC   ,WCRING   ,WNEW     ,
     &            WPMX     ,WSMX     ,XCRINR   ,XCRINV   ,LIMC     ,
     &            LIMW     ,LC1VAP   ,NTVGLA   ,NTVMER
      USE YOMVDOZ  , ONLY : VDHJS    ,VDHJH    ,VDHNS    ,VDHNH    ,
     &            VDPJS    ,VDPJH    ,VDPNS    ,VDPNH    ,VDEJS    ,
     &            VDEJH    ,VDENS    ,VDENH    ,VDAJS    ,VDAJH    ,
     &            VDANS    ,VDANH    ,VDNJS    ,VDNJH    ,VDNNS    ,
     &            VDNNH    ,VOZNJ    ,VOZHS    ,LRDIFOZ  ,LRDEPOZ

      IMPLICIT LOGICAL(L)
#include "namphy1.h"
#include "namvdoz.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values

!  Snow , Sea-Ice
      ALCRIN=0.7
      ALRCN1=1.E-03
      ALRCN2=2.5E-03
      EMCRIN=0.98
      WCRIN=10.
      TMERGL=271.23
!  Characteristics of ice and sea
      NTVGLA=2
      NTVMER=1
      RD2GLA=8.
      RD2MER=8.
      ALBGLA=.65
      ALBMER=.07
      EMMGLA=.97
      EMMMER=.96
      RZ0GLA=.001
      RZ0MER=.001
      RZHGLA=.001
      RZHMER=.001
!  Usual - soil
      HSOL=1.0E-05
      HSOLIT0=0.35
      HSOLIWR=6.
      RTINER=5.
      WPMX=100.
      WSMX=20.
      SODELX(0)=1./SQRT(1.+2.*RPI)
      DO J=1,9
        SODELX(J)=SODELX(J-1)*2.*RPI
      ENDDO
!  Relaxation
      OMTPRO=0.
      OMWPRO=0.
!  ISBA - soil
      EA=-0.54
      GA=732.42E-3
      G1B=0.137
      G2B=3.5
      G1P=0.134
      G2P=3.4
      GC1=0.5
      GC2=10.
      GC3=8.
      GCONV=1.E3

      G1WSAT=-1.08E-3
      G2WSAT=494.31E-3
      EWFC=0.35
      GWFC=89.0467E-3
      EWWILT=0.5
      GWWILT=37.1342E-3
      EC2REF=-0.95
      GC2REF=13.82
      G1CGSAT=-1.5571E-8
      G2CGSAT=-1.441E-8
      G3CGSAT=4.70217E-6
      G1C1SAT=5.58E-3
      G2C1SAT=84.88E-3
      GC31=5.3275
      GC32=-1.043

      RD1=1.E-2
      RC1MAX=100.
      RCTGLA=5.5E-6
      RCGMAX=2.E-5
      LIMC=.FALSE.
      LIMW=.FALSE.
!  ISBA - vegetation
      GF1=0.55
      GWLEX=2./3.
      GWLMX=0.2
      RSMAX=5000.
      DO J=1,18
        GF3(J)=0.
        GF4(J)=0.0016
        RCTVEG(J)=2.E-5
        RGL(J)=100.
        TREF4(J)=298.
      ENDDO
      GF3(4)=40.
      RGL(4)=30.
!  ISBA - roughness length
      GCZ0H(0,1)=6.8741
      GCZ0H(1,1)=2.6933
      GCZ0H(2,1)=-0.3601
      GCZ0H(3,1)=0.0154
      GCZ0H(0,2)=0.5233
      GCZ0H(1,2)=-0.0815
      GCZ0H(2,2)=0.0135
      GCZ0H(3,2)=-0.001
      GCZ0H(0,3)=3.2165
      GCZ0H(1,3)=4.3431
      GCZ0H(2,3)=0.536
      GCZ0H(3,3)=-0.0781
      GCZ0H(0,4)=0.5802
      GCZ0H(1,4)=-0.1571
      GCZ0H(2,4)=0.0327
      GCZ0H(3,4)=-0.0026
!  ISBA - snow
      ALBMAX=0.85
      ALBMIN=0.50
      RHOMAX=0.3
      RHOMIN=0.1
      TOEXP=0.24/86400.
      TOLIN=0.008/86400.
      WCRINC=70.
      WCRING=10.
      WNEW=10.
      XCRINR=1./RG
      XCRINV=10000.
      GSNC1=RPI/(2.22*RCS*RDAY*1000.)
      GSNC2=2.885 
!   ISBA - C1 vapour phase
      LC1VAP=.FALSE.
      GTSVAP=0.
      GC1S1= 1.19
      GC1S2=-5.09
      GC1S3=-1.464E+2
      GC1S4= 17.86E+2
      GC1Y1=10.
!   Soil freezing
      GVEGMX=1.
      GLAIMX=6.
      GNEIMX=1.
      GWPIMX=150.
      GCGEL=0.2
!  OZONE DIFFUSION AND DEPOSITION
      LRDIFOZ=.FALSE.
      LRDEPOZ=.FALSE.
      VOZNJ=1.
      VOZHS=1./86400.
      DO J=1,99
        VDHJS(J)=-999.
        VDHJH(J)=-999.
        VDHNS(J)=-999.
        VDHNH(J)=-999.
        VDPJS(J)=-999.
        VDPJH(J)=-999.
        VDPNS(J)=-999.
        VDPNH(J)=-999.
        VDEJS(J)=-999.
        VDEJH(J)=-999.
        VDENS(J)=-999.
        VDENH(J)=-999.
        VDAJS(J)=-999.
        VDAJH(J)=-999.
        VDANS(J)=-999.
        VDANH(J)=-999.
        VDNJS(J)=-999.
        VDNJH(J)=-999.
        VDNNS(J)=-999.
        VDNNH(J)=-999.
      ENDDO

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

      CALL POSNAM(NULNAM,'NAMPHY1')
      READ(NULNAM,NAMPHY1)
      CALL POSNAM(NULNAM,'NAMVDOZ')
      READ(NULNAM,NAMVDOZ)


!        2.5   Control for ISBA C1 Vapour phase
!              --------------------------------
      IF (GC1Y1.GT.60.) THEN
        CALL ABOR1 ('GC1Y1 FOR C1-VAPOUR PHASE IS BIGGER THAN 60.')
      ENDIF
!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY1 '')')

      WRITE(UNIT=KULOUT,FMT='(
     &    '' ALCRIN ='',E10.4,'' ALRCN1 ='',E10.4,'' ALRCN2 ='',E10.4
     &   ,'' EMCRIN ='',E10.4,'' WCRIN ='',E10.4,'' TMERGL ='',E10.4)')
     & ALCRIN,ALRCN1,ALRCN2,EMCRIN,WCRIN,TMERGL

      WRITE(UNIT=KULOUT,FMT='(
     &    '' NTVMER ='',I3,'' NTVGLA ='',I3
     &   ,'' RD2MER ='',E10.4,'' ALBMER='',E10.4,'' EMMMER ='',E10.4,/
     &   ,'' RD2GLA ='',E10.4,'' ALBGLA='',E10.4,'' EMMGLA ='',E10.4,/
     &   ,'' RZ0MER ='',E10.4,'' RZHMER='',E10.4
     &   ,'' RZ0GLA ='',E10.4,'' RZHGLA='',E10.4)')
     & NTVMER,NTVGLA,RD2MER,ALBMER,EMMMER
     &,RD2GLA,ALBGLA,EMMGLA,RZ0MER,RZHMER,RZ0GLA,RZHGLA
      WRITE(UNIT=KULOUT,FMT='(
     &    '' RTINER ='',E10.4,'' HSOL ='',E10.4,'' HSOLIT0 ='',E10.4
     &   ,'' HSOLIWR ='',E10.4,'' WPMX ='',E10.4
     &   ,'' WSMX ='',E10.4,'' OMTPRO ='',E10.4,'' OMWPRO ='',E10.4)')
     & RTINER,HSOL,HSOLIT0,HSOLIWR,WPMX,WSMX,OMTPRO,OMWPRO

      WRITE(UNIT=KULOUT,FMT='(
     &    '' EA ='',E10.4,'' GA ='',E10.4,'' G1B ='',E10.4
     &   ,'' G2B ='',E10.4,'' G1P ='',E10.4,'' G2P = '',E10.4,/
     &   ,'' GC1 ='',E10.4,'' GC2 ='',E10.4,'' GC3 ='',E10.4
     &   ,'' GCONV ='',E10.4)')
     & EA,GA,G1B,G2B,G1P,G2P,GC1,GC2,GC3,GCONV

      WRITE(UNIT=KULOUT,FMT='(
     &    '' G1WSAT ='',E10.4,'' G2WSAT ='',E10.4,'' EWFC ='',E10.4
     &   ,'' GWFC ='',E10.4,/,'' EWWILT ='',E10.4,'' GWWILT ='',E10.4
     &   ,'' EC2REF ='',E10.4,'' GC2REF ='',E10.4,/
     &   ,'' G1CGSAT ='',E10.4,'' G2CGSAT ='',E10.4,'' G3CGSAT =''
     &   ,E10.4,'' G1C1SAT ='',E10.4,'' G2C1SAT ='',E10.4)')
     & G1WSAT,G2WSAT,EWFC,GWFC,EWWILT,GWWILT,EC2REF,GC2REF,
     & G1CGSAT,G2CGSAT,G3CGSAT,G1C1SAT,G2C1SAT

      WRITE(UNIT=KULOUT,FMT='(
     &    '' RD1 ='',E10.4,'' RC1MAX ='',E10.4,'' RCTGLA ='',E10.4
     &   ,'' RCGMAX ='',E10.4,''  LIMC ='',L2,'' LIMW ='',L2)')
     & RD1,RC1MAX,RCTGLA,RCGMAX,LIMC,LIMW

      WRITE(UNIT=KULOUT,FMT='(
     &    '' GC1S1 ='',E10.4,'' GC1S2 ='',E10.4,'' GC1S3 ='',E10.4
     &   ,'' GC1S4 ='',E10.4,''  GC1Y1 ='',E10.4,'' LC1VAP ='',L2
     &   ,'' GTSVAP ='',E10.4)')
     & GC1S1,GC1S2,GC1S3,GC1S4,GC1Y1,LC1VAP,GTSVAP

      WRITE(UNIT=KULOUT,FMT='(
     &    '' GVEGMX ='',E10.4,'' GLAIMX ='',E10.4,'' GNEIMX ='',E10.4
     &   ,'' GWPIMX ='',E10.4,'' GCGEL  ='',E10.4)')
     & GVEGMX,GLAIMX,GNEIMX,GWPIMX,GCGEL 

      WRITE(UNIT=KULOUT,FMT='(
     &    '' GCZ0H ='',/,4(1X,4E11.4,/))')
     & GCZ0H

      WRITE(UNIT=KULOUT,FMT='(
     &    '' GF1 ='',E10.4,'' GWLEX ='',E10.4,'' GWLMX ='',E10.4
     &   ,'' RSMAX ='',E10.4,/
     &   ,'' GF3 ='',/,2(1X,9E11.4,/),'' GF4 ='',/,2(1X,9E11.4,/)
     &   ,'' RCTVEG ='',/,2(1X,9E11.4,/),'' RGL ='',/,2(1X,9E11.4,/)
     &   ,'' TREF4 ='',/,2(1X,9E11.4,/))')
     & GF1,GWLEX,GWLMX,RSMAX,GF3,GF4,RCTVEG,RGL,TREF4

      WRITE(UNIT=KULOUT,FMT='(
     &      '' ALBMAX = '',E10.4,'' ALBMIN = '',E10.4
     &     ,'' RHOMAX = '',E10.4,'' RHOMIN = '',E10.4,/
     &     ,'' TOEXP = '',E10.4,'' TOLIN = '',E10.4
     &     ,'' WCRINC = '',E10.4,'' WCRING = '',E10.4,/
     &     ,'' WNEW = '',E10.4
     &     ,'' XCRINR = '',E10.4,'' XCRINV = '',E10.4)')
     & ALBMAX,ALBMIN,RHOMAX,RHOMIN,TOEXP,TOLIN,WCRINC,WCRING,WNEW,
     & XCRINR,XCRINV

      WRITE(UNIT=KULOUT,FMT='('' SODELX = ''/5E11.4/5E11.4)') SODELX
      IF(NCSS.GT.9)  CALL ABOR1(' TOO MANY SOIL LAYERS !')

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMVDOZ '')')

      WRITE(UNIT=KULOUT,FMT='('' LRDIFOZ ='',L2,'' LRDEPOZ ='',L2)')
     & LRDIFOZ,LRDEPOZ

      IF (LRDIFOZ.AND.LRDEPOZ) THEN
        WRITE(UNIT=KULOUT,FMT='(
     &  '' VOZNJ ='',F10.5,'' VOZHS ='',F10.5)')
     &  VOZNJ,VOZHS
        DO IVEG=1,99
          IF((VDHJS(IVEG).NE.-999.).OR.(VDHJH(IVEG).NE.-999.).OR.
     &     (VDHNS(IVEG).NE.-999.).OR.(VDHNH(IVEG).NE.-999.).OR.
     &     (VDPJS(IVEG).NE.-999.).OR.(VDPJH(IVEG).NE.-999.).OR.
     &     (VDPNS(IVEG).NE.-999.).OR.(VDPNH(IVEG).NE.-999.).OR.
     &     (VDEJS(IVEG).NE.-999.).OR.(VDEJH(IVEG).NE.-999.).OR.
     &     (VDENS(IVEG).NE.-999.).OR.(VDENH(IVEG).NE.-999.).OR.
     &     (VDAJS(IVEG).NE.-999.).OR.(VDAJH(IVEG).NE.-999.).OR.
     &     (VDANS(IVEG).NE.-999.).OR.(VDANH(IVEG).NE.-999.).OR.
     &     (VDNJS(IVEG).NE.-999.).OR.(VDNJH(IVEG).NE.-999.).OR.
     &     (VDNNS(IVEG).NE.-999.).OR.(VDNNH(IVEG).NE.-999.))THEN
            WRITE(UNIT=KULOUT,FMT='('' IVEJ ='',I2
     &       ,'' VDHJS ='',E9.3,'' VDHJH ='',E9.3,'' VDHNS ='',E9.3
     &       ,'' VDHNH ='',E9.3)')
     &       IVEG,VDHJS(IVEG),VDHJH(IVEG),VDHNS(IVEG),VDHNH(IVEG) 
            WRITE(UNIT=KULOUT,FMT='('' IVEJ ='',I2
     &       ,'' VDPJS ='',E9.3,'' VDPJH ='',E9.3,'' VDPNS ='',E9.3
     &       ,'' VDPNH ='',E9.3)')
     &       IVEG,VDPJS(IVEG),VDPJH(IVEG),VDPNS(IVEG),VDPNH(IVEG)
            WRITE(UNIT=KULOUT,FMT='('' IVEJ ='',I2
     &       ,'' VDEJS ='',E9.3,'' VDEJH ='',E9.3,'' VDENS ='',E9.3
     &       ,'' VDENH ='',E9.3)')
     &       IVEG,VDEJS(IVEG),VDEJH(IVEG),VDENS(IVEG),VDENH(IVEG)
            WRITE(UNIT=KULOUT,FMT='('' IVEJ ='',I2
     &       ,'' VDAJS ='',E9.3,'' VDAJH ='',E9.3,'' VDANS ='',E9.3
     &       ,'' VDANH ='',E9.3)')
     &       IVEG,VDAJS(IVEG),VDAJH(IVEG),VDANS(IVEG),VDANH(IVEG)
            WRITE(UNIT=KULOUT,FMT='('' IVEJ ='',I2
     &       ,'' VDNJS ='',E9.3,'' VDNJH ='',E9.3,'' VDNNS ='',E9.3
     &       ,'' VDNNH ='',E9.3)')
     &       IVEG,VDNJS(IVEG),VDNJH(IVEG),VDNNS(IVEG),VDNNH(IVEG)
          ENDIF
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHY1
