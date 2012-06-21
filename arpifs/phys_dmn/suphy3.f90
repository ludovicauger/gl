      SUBROUTINE SUPHY3(KULOUT)

!**** *SUPHY3*   - Initialize common YOMPHY3 physics radiative
!                  constants

!     Purpose.
!     --------
!           Initialize YOMPHY3, the common that contains the parameters
!           for the radiation part of the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SUPHY3(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY3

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
!        Ajout de GCE4 et
!         modification de toutes les constantes optiques : 91-2-1
!        Ajout des nuages de glace : 92-04, L. Labbe.
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified 97-04-17 J.M. Piriou: radiative coefficients default values, and new QSUSX default.
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY3  , ONLY : GCA      ,GCB      ,GCC      ,VDP      ,
     &            VNP      ,BSFSA    ,BSFSI    ,BSFSN    ,BSFTA    ,
     &            BSFTI    ,BSFTN    ,EARRT    ,EOASA    ,EOASI    ,
     &            EOASN    ,EOATA    ,EOATI    ,EOATN    ,EODSA    ,
     &            EODSI    ,EODSN    ,EODTA    ,EODTI    ,EODTN    ,
     &            EORAY    ,GCD4     ,GCE4     ,QCO2     ,QLIMI    ,
     &            QLIP0    ,QSUSX    ,RII0     ,USAA     ,USAI     ,
     &            USAN     ,USBA     ,USBI     ,USBN

      IMPLICIT LOGICAL(L)
#include "namphy3.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values

      BSFSA=.3490
      BSFSI=.3246
      BSFSN=.3300
      BSFTA=.3471
      BSFTI=.3268
      BSFTN=.3583
      EARRT=0.001324
      EOASA=.6727E-01
      EOASI=.6820E-02
      EOASN=.2230E-01
      EOATA=.5037E-01
      EOATI=.2987E+01
      EOATN=.9059E+01
      EODSA=.3665E+00
      EODSI=.1419E+01
      EODSN=.6558E+01
      EODTA=.1766E-01
      EODTI=.1065E+01
      EODTN=.4301E+01
      EORAY=.8606E-06
      GCA(1)=.8041E-01
      GCA(2)=.1456E+00
      GCA(3)=.4787E+01
      GCA(4)=.2102E+04
      GCA(5)=.1334E+01
      GCA(6)=.1551E-04
      GCB(1)=.8968E+07
      GCB(2)=.2413E+10
      GCB(3)=.3548E+05
      GCB(4)=.6370E+10
      GCB(5)=.8499E+11
      GCB(6)=.1012E+06
      GCC(1)=.5925E-10
      GCC(2)=.1842E-10
      GCC(3)=.2532E-07
      GCC(4)=.1953E+07
      GCC(5)=.1734E-11
      GCC(6)=.1225E-16
      GCD4=.3608E-69
      GCE4=.7563E+04
      QCO2=.5366E-03
      QLIMI=15000.
      QLIP0=8.E+06
      QSUSX=3.3E-05
      USAA=-.3020
      USAI=-.3508
      USAN=-.3400
      USBA=0.
      USBI=0.
      USBN=0.
      VDP(1,1)=.21868E+02
      VDP(2,1)=.17453E+02
      VDP(3,1)=.68918E+00
      VDP(4,1)=.23456E-03
      VDP(5,1)=.22317E-09
      VDP(1,2)=.48401E+02
      VDP(2,2)=.18648E+02
      VDP(3,2)=.35199E-01
      VDP(4,2)=.63691E-06
      VDP(5,2)=.86395E-13
      VDP(1,3)=.76948E+02
      VDP(2,3)=.41056E+01
      VDP(3,3)=.42667E-03
      VDP(4,3)=0.
      VDP(5,3)=0.
      VDP(1,4)=.27241E+03
      VDP(2,4)=.57091E+04
      VDP(3,4)=.14393E+05
      VDP(4,4)=.29879E+04
      VDP(5,4)=.25382E+02
      VDP(1,5)=.86942E+02
      VDP(2,5)=.32186E+03
      VDP(3,5)=.10775E+03
      VDP(4,5)=.21261E+01
      VDP(5,5)=.40003E-02
      VDP(1,6)=.24408E+02
      VDP(2,6)=.81919E+01
      VDP(3,6)=.72193E+01
      VDP(4,6)=.56230E+00
      VDP(5,6)=.25384E-02
      VNP(1,1)=.69926E+01
      VNP(2,1)=.63915E+00
      VNP(3,1)=.28896E-03
      VNP(4,1)=.10050E-08
      VNP(5,1)=.99037E-16
      VNP(1,2)=.31105E+01
      VNP(2,2)=.14225E-01
      VNP(3,2)=.69355E-06
      VNP(4,2)=.36087E-12
      VNP(5,2)=.44113E-20
      VNP(1,3)=.23659E+01
      VNP(2,3)=.11139E-02
      VNP(3,3)=.10618E-05
      VNP(4,3)=0.
      VNP(5,3)=0.
      VNP(1,4)=.19810E+03
      VNP(2,4)=.46954E+04
      VNP(3,4)=.22512E+04
      VNP(4,4)=.52461E+02
      VNP(5,4)=.11645E+00
      VNP(1,5)=.46348E+02
      VNP(2,5)=.35630E+02
      VNP(3,5)=.33005E+01
      VNP(4,5)=.18045E-01
      VNP(5,5)=.88667E-05
      VNP(1,6)=.47413E+01
      VNP(2,6)=.16334E+01
      VNP(3,6)=.48164E+00
      VNP(4,6)=.56140E-02
      VNP(5,6)=.67790E-04

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF


!     Remark : the values or RII0 is calculated and not set up

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

      CALL POSNAM(NULNAM,'NAMPHY3')
      READ(NULNAM,NAMPHY3)
!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY3 '')')
      WRITE(UNIT=KULOUT,FMT='('' BSFSA = '',E10.4,'' BSFSI = '',E10.4
     &   ,'' BSFSN = '',E10.4,'' BSFTA = '',E10.4,'' BSFTI = '',E10.4,/
     &   ,'' BSFTN = '',E10.4,'' EARRT = '',E10.4,'' EOASA = ''
     &   ,E10.4,'' EOASI = '',E10.4,'' EOASN = '',E10.4
     &   ,'' EOATA = '',E10.4,/,'' EOATI = '',E10.4,'' EOATN = '',E10.4
     &   ,'' EODSA = '',E10.4,'' EODSI = '',E10.4,'' EODSN = '',E10.4
     &   ,'' EODTA = '',E10.4,/,'' EODTI = '',E10.4
     &   ,'' EODTN = '',E10.4,'' EORAY = '',E10.4,/
     &   ,'' GCA(6) = '',6E11.4,/,'' GCB(6) = '',6E11.4,/,'' GCC(6) = ''
     &   ,6E11.4,/,'' GCD4 = '',E11.4,'' GCE4 = '',E11.4,/
     &   ,'' QCO2 = '',E10.4,'' QLIP0 = '',E10.4
     &   ,'' USAA = '',E10.4,'' USAI = '',E10.4,'' USAN = '',E10.4
     &   ,'' USBA = '',E10.4,/,'' USBI = '',E10.4,'' USBN = '',E10.4,/
     &   ,'' VDP(5,6) = '',5E12.5,/,5(12X,5E12.5,/)
     &   ,'' VNP(5,6) = '',5E12.5,/,5(12X,5E12.5,/)
     &   ,'' QLIMI = '',E10.4,'' QSUSX = '',E10.4)')
     & BSFSA,BSFSI,BSFSN,BSFTA,BSFTI,BSFTN,EARRT,EOASA,EOASI,EOASN,
     & EOATA,EOATI,EOATN,EODSA,EODSI,EODSN,EODTA,EODTI,EODTN,EORAY,
     & GCA,GCB,GCC,GCD4,GCE4,QCO2,QLIP0,USAA,USAI,USAN,USBA,USBI,USBN,
     & VDP,VNP,QLIMI,QSUSX

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHY3
