      SUBROUTINE SUPHY0(KULOUT)

!**** *SUPHY0*   - Initialize common YOMPHY0 physics atmospheric
!                  constants

!     Purpose.
!     --------
!           Initialize YOMPHY0, the common that contains the parameters
!           for the atmospheric part of the physics of the model.

!**   Interface.
!     ----------
!        *CALL* *SUPHY0(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY0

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
!        Ajout de GWDAMP (J.-F. Geleyn) : 91-2-2
!        Modified by Michel Deque 91-04-01 (param. for convect. clouds)
!        Ajout de HOBST, NPCLO1/2, XNBMAX et REVGSL, remplacement de
!           GWDCOE par GWDSE (J.-F. Geleyn, M. Deque, L. Labbe) : 92-4-8
!        Ajout de VZ0CM (E. Bazile) : 92-3-27
!        Modified by C. Castejon and E. Gerard 92-02-28 (stat. clouds)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by M. Deque : 95-03-20 (USURIC and USUPRC)
!        Modified by J.F. Geleyn C. Bossuet : 95-12-20 (GWDBC)
!        Modified by Luc Gerard: 97-02-26 (entrainement de la qte de mvt horizontale).
!        Modified by J.M. Piriou: 97-02-28 (schema de nebulosite ACNEBN).
!        Modified by J.M. Piriou: 97-04-17 (valeurs par defaut).
!        Modified by J.L. Ricard : seuil (SCO) sur les precip. conv. 
!                                  modif de la turbulence residuelle
!        Modified by J.M. Piriou: 97-08-21 (introduce Xu-Randall cloudiness).
!        Modified by M. Deque   : 97-10-21 (introduce GWD lift).
!        Modified by M. Deque   : 98-02-21 (new mixing length profile).
!        Modified by V. Lorant  : 98-08-05 (new mixing length profile).
!        Modified by J.M. Piriou: 98-02-11 (introduce downdrafts tuning parameters).
!        Modified by J.M. Piriou: 98-03-10 (introduce GRCVPP)
!        Modified by L. Gerard  : 98-11-30 (TUDGP, TDDGP, GCOMOD)
!        Modified by R. EL Khatib :98-12-14 Remove LRDSPIL
!        Modified by J.M. Piriou: 99-01-04 (introduce GCVADS, GCVBETA)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY0  , ONLY : TYM      ,NPCLO1   ,NPCLO2   ,
     &            AERCS1   ,AERCS3   ,AERCS5   ,ALMAV    ,BEDIFV   ,
     &            EADPHC   ,ECMNP    ,EDB      ,EDC      ,EDD      ,
     &            EVAP     ,FONT     ,GALP     ,GCCSV    ,GCOMOD   ,
     &            GCVADS   ,GCVBETA  ,
     &            GDDEVA   ,GDDSDE   ,GRCVPP   ,GWDAMP   ,
     &            GWDBC    ,GWDCCO   ,GWDCD    ,GWDLT    ,AHCLPV   ,
     &            GWDSE    ,HOBST    ,
     &            HUCOE    ,HUCOE2   ,HUTIL    ,QSMIN    ,QSNEBC   ,
     &            QSNEBS   ,QSSUSC   ,QSSUSS   ,QXRAL    ,QXRDEL   ,
     &            QXRR     ,REVGSL   ,RTCAPE   ,SCDW     ,SCFF     ,
     &            SCO      ,
     &            SECHC    ,SENSL    ,SEXPC    ,SGAMMA   ,SKDET    ,
     &            SMC0     ,SNNBCO   ,SPNBCO   ,SPNCPP   ,SSCTOP   ,
     &            SSEVV    ,SXNBCO   ,TCA      ,TCT      ,TCW      ,
     &            TENTR    ,TENTRX   ,TDDGP    ,TUDGP    ,TURB     ,
     &            TVF      ,
     &            UHDIFV   ,USDMLT   ,USUPRC   ,USURIC   ,VCHRNK   ,
     &            VKARMN   ,VZ0CM    ,XNBMAX   ,LSUDW    ,LSUPR    ,
     &            GWDLT    ,AHCLPV   ,RICRLM   ,XBLM     ,XMINLM   ,
     &            XMAXLM   ,XWSALM   ,XWSBLM

      IMPLICIT LOGICAL(L)
#include "namphy0.h"
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values

      AERCS1=0.2726
      AERCS3=-0.4239
      AERCS5=0.3595
      ALMAV=75.
      BEDIFV=0.4
      EADPHC=.7
      ECMNP=10000.
      EDB=5.
      EDC=5.
      EDD=5.
      EVAP=4.8E+06
      FONT=2.4E+04
      GALP=0.53
      GCCSV=0.
      GCOMOD=1.
      GCVADS=0.
      GCVBETA=0.
      GDDEVA=0.5
      GDDSDE=0.5
      GRCVPP=1.
      GWDAMP=0.6
      GWDBC=2.
      GWDCCO=1.
      GWDCD=8.5
      GWDLT=0.
      GWDSE=3.5E-03
      HOBST=3.
      HUCOE=2.3
      HUCOE2=0.4
      HUTIL=0.9
      LSUDW=.FALSE.
      LSUPR=.FALSE.
      NPCLO1=1
      NPCLO2=1
      QSMIN=1.E-4
      QSNEBC=26000.
      QSNEBS=0.7
      QSSUSC=1.
      QSSUSS=0.25
      QXRAL=100.
      QXRDEL=0.49
      QXRR=0.25
      REVGSL=80.
      RTCAPE=10800.
      SCDW=.4
      SCFF=100.
      SCO=0.
      SECHC=250000.
      SENSL=1.
      SEXPC=3.
      SGAMMA=.25
      SKDET=8.E-06
      SMC0=.065
      SNNBCO=0.
      SPNBCO=3000.
      SPNCPP=2.
      SSCTOP=.8
      SSEVV=-5.
      SXNBCO=0.5
      TCA=1.
      TCT=1.E-4
      TCW=8.E-4
      TENTR=5.E-06
      TENTRX=4.E-05
      TDDGP=0.
      TUDGP=0.
      TURB=1.
      TVF=1.
      TYM(1)=0.92
      TYM(2)=0.74
      TYM(3)=16.6
      TYM(4)=10.1
      TYM(5)=0.08
      UHDIFV=2.5E-04
      USDMLT=1.25E+04
      USUPRC=0.
      USURIC=0.5
      VCHRNK=0.021
      VKARMN=0.4
      VZ0CM=0.5E-04
      XNBMAX=1.
      AHCLPV=1000.
      RICRLM=0.5
      XBLM=6.5
      XMAXLM=3000.
      XMINLM=500.
      XWSALM=0.1
      XWSBLM=7.0

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

      CALL POSNAM(NULNAM,'NAMPHY0')
      READ(NULNAM,NAMPHY0)
!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMPHY0 '')')
      WRITE(UNIT=KULOUT,FMT='('' AERCS1 = '',E10.4,'' AERCS3 = '',E10.4
     & ,'' AERCS5 = '',E10.4,'' ALMAV = '',E10.4,'' ECMNP = '',E10.4
     & ,'' EDB = '',E10.4,/,'' EDC = '',E10.4,'' EDD = '',E10.4
     & ,'' EVAP = '',E10.4,'' FONT = '',E10.4,'' GWDAMP = '',E10.4
     & ,'' GWDSE = '',E10.4,'' GWDBC = '',E10.4,/
     & ,'' GWDCD = '',E10.4,/
     & ,'' HUCOE = '',E10.4,'' HUTIL = '',E10.4
     & ,'' VCHRNK = '',E10.4,'' VKARMN = '',E10.4
     & ,'' SNNBCO = '',E10.4,/,'' SPNBCO = '',E10.4
     & ,'' SXNBCO = '',E10.4,'' HOBST = '',E10.4,'' NPCLO1 = '',I4
     & ,'' NPCLO2 = '',I4,'' REVGSL = '',E10.4,/
     & ,'' RTCAPE= '',E10.4,'' GCOMOD= '',E10.4,/
     & ,'' UHDIFV = '',E10.4,'' VZ0CM = '',E10.4
     & ,'' XNBMAX = '',E10.4,'' GALP = '',E10.4,'' SENSL = '',E10.4
     & ,'' TCA = '',E10.4,/,'' TCT = '',E10.4,'' TCW = '',E10.4
     & ,'' TURB = '',E10.4,'' TVF = '',E10.4,/
     & ,'' TYM = '',5E11.4,'' QSMIN = '',E10.4,/
     & ,'' BEDIFV = '',E10.4,'' SCO = '',E10.4
     & ,'' USDMLT = '',E10.4,'' SCDW = '',E10.4
     & ,'' SCFF = '',E10.4,'' SECHC = '',E10.4,/
     & ,'' SEXPC = '',E10.4,'' SGAMMA = '',E10.4
     & ,'' SKDET = '',E10.4,'' GDDEVA = '',E10.4,'' GDDSDE = '',E10.4,/
     & ,'' SMC0 = '',E10.4,'' SSEVV = '',E10.4
     & ,'' LSUDW = '',L5,'' LSUPR = '',L5,/
     & ,'' GWDCCO = '',E10.4,'' EADPHC = '',E10.4
     & ,'' HUCOE2 = '',E10.4,'' SPNCPP = '',E10.4,/
     & ,'' SSCTOP = '',E10.4,'' TENTR = '',E10.4,'' TENTRX = '',E10.4
     & ,'' TUDGP = '',E10.4,'' TDDGP = '',E10.4
     & ,'' GRCVPP = '',E10.4
     & )')
     & AERCS1,AERCS3,AERCS5,ALMAV,ECMNP,EDB,EDC,EDD,EVAP,FONT,GWDAMP,
     & GWDSE,GWDBC,GWDCD,
     & HUCOE,HUTIL,VCHRNK,VKARMN,SNNBCO,SPNBCO,SXNBCO,HOBST,
     & NPCLO1,NPCLO2,REVGSL,RTCAPE,GCOMOD,
     & UHDIFV,VZ0CM,XNBMAX,GALP,SENSL,TCA,TCT,TCW,
     & TURB,TVF,TYM,QSMIN,BEDIFV,SCO,USDMLT,
     & SCDW,SCFF,SECHC,SEXPC,SGAMMA,
     & SKDET,GDDEVA,GDDSDE,SMC0,SSEVV,LSUDW,LSUPR,GWDCCO,EADPHC,
     & HUCOE2,SPNCPP,SSCTOP,
     & TENTR,TENTRX,TUDGP,TDDGP,GRCVPP
      WRITE(UNIT=KULOUT,FMT='('' USUPRC = '',E10.4,'' USURIC = '',E10.4
     & ,'' QSNEBC = '',E10.4,'' QSNEBS = '',E10.4
     & ,'' QSSUSC = '',E10.4,'' QSSUSS = '',E10.4
     & ,'' GCCSV  = '',E10.4,/
     & ,'' QXRAL  = '',E10.4
     & ,'' QXRDEL = '',E10.4,'' QXRR   = '',E10.4,/
     & ,'' GWDLT  = '',E10.4,'' AHCLPV = '',E10.4,/
     & ,'' GCVADS = '',E10.4,'' GCVBETA= '',E10.4
     & ,'' RICRLM = '',E10.4,'' XBLM   = '',E10.4
     & ,'' XMINLM = '',E10.4,'' XMAXLM = '',E10.4
     &     )')
     & USUPRC,USURIC,QSNEBC,QSNEBS,QSSUSC,QSSUSS,GCCSV,QXRAL,QXRDEL,QXRR
     & ,GWDLT,AHCLPV,GCVADS,GCVBETA,RICRLM,XBLM,XMINLM,XMAXLM
      WRITE(UNIT=KULOUT,FMT='('' XWSALM = '',E10.4,'' XWSBLM = '',E10.4
     &     )')
     & XWSALM,XWSBLM

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPHY0
