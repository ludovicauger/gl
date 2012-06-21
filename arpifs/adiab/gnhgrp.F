      SUBROUTINE GNHGRP (KPROMA,KSTART ,KPROF  ,KFLEV  ,PVC
     &                  ,PRTR  ,PRTL   ,PRTM   ,PREL   ,PREM
     &                  ,PRPP  ,PLNPR  ,PALPH  ,POROGL ,POROGM
     &                  ,PRE0F ,POROGLL,POROGMM,POROGLM
     &                  ,PSPD0L,PSPD0M
     &                  ,PVORT0,PDIVT0 ,PSVD0L,PSVD0M
     &                  ,PUT0  ,PUT0L  ,PVT0  ,PVT0L   ,PSPD0
     &                  ,PRDELP,PRGTR  ,PSITLAF,PSIDPHI,PSITLAH
     &                  ,PSGRTL,PSGRTM ,PGPHL ,PGPHM   ,PGRAWL ,PGRAWM
     &                  )

#ifdef DOC
!**** *GNHGRP* - Computation of the pressure force in nonhydrostatic

!     Purpose.
!     --------
!               Computaion of the pressure force in nonhydrostatic

!**   Interface.
!     ----------
!        *CALL* *GNHGRP(...

!        Explicit arguments :
!        --------------------
!     KPROMA                  :  horizontal dimension
!     KSTART                  :  start of work
!     KPROF                   :  working length
!     KFLEV                   :  number of levels
!     PVC            (KFLEV)  :  VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     PRTR  (KPROMA,  KFLEV)  :  R(air)*temperature/(1+PROND)
!     PRTL  (KPROMA,  KFLEV)  :  zonal component of GRAD(RT)
!     PRTM  (KPROMA,  KFLEV)  :  meridional component of GRAD(RT)
!     PREL  (KPROMA)          :  zonal gradient of surface pressure
!     PREM  (KPROMA)          :  meridional gradient of surface pressure
!     PRPP  (KPROMA   KFLEV)  :  1./ Pl.Pl-1
!     PLNPR (KPROMA   KFLEV)  :  approx of log of Pl/Pl-1
!     PALPH (KPROMA   KFLEV)  :  alpha l
!     POROGL(KPROMA)          :  zonal gradient of orography
!     POROGM(KPROMA)          :  meridional gradient of orography
!     PRE0F (KPROMA,  KFLEV)  :  full level pressure
!     POROGLL(KPROMA)         :  second zonal gradient of orography
!     POROGMM(KPROMA)         :  second meridional gradient of orography
!     POROGLM(KPROMA)         :  second mixed gradient of orography
!     PSPD0L(KPROMA,  KFLEV)  :  zonal comp. of P-hat  gradient
!     PSPD0M(KPROMA,  KFLEV)  :  meridional comp. of P-hat  gradient
!     PVORT0(KPROMA,  KFLEV)  :  vorticity
!     PDIVT0(KPROMA,  KFLEV)  :  divergence
!     PSVD0L(KPROMA,  KFLEV)  :  zonal comp. of d-hat  gradient
!     PSVD0M(KPROMA,  KFLEV)  :  meridional comp. of d-hat  gradient
!     PUT0  (KPROMA,  KFLEV)  :  zonal wind component
!     PUT0L (KPROMA,  KFLEV)  :  zonal derivative of zonal wind component
!     PVT0  (KPROMA,  KFLEV)  :  meridional wind component
!     PVT0L (KPROMA,  KFLEV)  :  meridional derivative of mer. wind component
!     PSPD0 (KPROMA,  KFLEV)  :  P-hat
!     PRDELP(KPROMA,  KFLEV)  :  1./(Pk - Pk-1)
!     PRGTR (KPROMA,  KFLEV)  :  conversion term (part of nabla( log p))
!     PSITLAF        (KFLEV)  :  full-level basic pressure
!     PSIDPHI        (KFLEV)  :  basic geopot. diff. accros layers
!     PSITLAH      (0:KFLEV)  :  half-level basic pressure
!     PSGRTL(KPROMA,  KFLEV)  :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV)  :  meridional comp. of pressure gradient force
!     PGPHL (KPROMA,0:KFLEV)  :  zonal comp. of geopotential gradient
!     PGPHM (KPROMA,0:KFLEV)  :  meridional comp. of geopotential gradient
!     PGRAWL(KPROMA,0:KFLEV)  :  zonal comp. of w  gradient * g
!     PGRAWM(KPROMA,0:KFLEV)  :  meridional comp. of w  gradient * g

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------


!     Reference.
!     ----------
!        See  documentation

!     Author.
!     -------
!        Radmila Bubnova

!     Modifications.
!     --------------
!        Original : 93-05-04
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PVC           (KFLEV)
      REAL PRTR   (KPROMA,KFLEV)
      REAL PRTL   (KPROMA,KFLEV)    , PRTM   (KPROMA,  KFLEV)
      REAL PREL   (KPROMA)          , PREM   (KPROMA)
      REAL PRPP   (KPROMA,  KFLEV)
      REAL PLNPR  (KPROMA,KFLEV)    , PALPH  (KPROMA,  KFLEV)
      REAL POROGL (KPROMA)          , POROGM (KPROMA)
      REAL PRE0F  (KPROMA,KFLEV)
      REAL POROGLL(KPROMA)          , POROGMM(KPROMA)
      REAL POROGLM(KPROMA)
      REAL PSPD0L (KPROMA,KFLEV)    , PSPD0M (KPROMA,  KFLEV)
      REAL PVORT0 (KPROMA,KFLEV)    , PDIVT0 (KPROMA,  KFLEV)
      REAL PSVD0L (KPROMA,KFLEV)    , PSVD0M (KPROMA,  KFLEV)
      REAL PUT0   (KPROMA,KFLEV)    , PVT0   (KPROMA,  KFLEV)
      REAL PUT0L  (KPROMA,KFLEV)    , PVT0L  (KPROMA,  KFLEV)
      REAL PRGTR  (KPROMA,  KFLEV)
      REAL PRDELP (KPROMA,KFLEV)
      REAL PSPD0  (KPROMA,KFLEV)
      REAL PSITLAF(KFLEV)           , PSIDPHI(KFLEV)
      REAL PSITLAH(0:KFLEV)

      REAL PSGRTL(KPROMA,  KFLEV) , PSGRTM(KPROMA,  KFLEV)
      REAL PGPHL (KPROMA,0:KFLEV) , PGPHM (KPROMA,0:KFLEV)
      REAL PGRAWL(KPROMA,0:KFLEV) , PGRAWM(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------

      REAL ZTILP (KPROMA,0:KFLEV)
      REAL ZTILPL(KPROMA,0:KFLEV) , ZTILPM(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

      ZPISTAR = PSITLAH(KFLEV)

      DO JROF=KSTART,KPROF
        PGPHL (JROF,KFLEV)=POROGL(JROF)
        PGPHM (JROF,KFLEV)=POROGM(JROF)
        PGRAWL(JROF,KFLEV)=PUT0L(JROF,KFLEV)*POROGL (JROF) +
     &   PUT0 (JROF,KFLEV)*POROGLL(JROF) +
     &   PVT0L(JROF,KFLEV)*POROGM (JROF) +
     &   PVT0 (JROF,KFLEV)*POROGLM(JROF)

        ZUT0M = PVT0L (JROF,KFLEV) - PVORT0(JROF,KFLEV)
        ZVT0M = PDIVT0(JROF,KFLEV) - PUT0L (JROF,KFLEV)

        PGRAWM(JROF,KFLEV)=ZUT0M            *POROGL (JROF) +
     &   PUT0 (JROF,KFLEV)*POROGLM(JROF) +
     &   ZVT0M            *POROGM (JROF) +
     &   PVT0 (JROF,KFLEV)*POROGMM(JROF)

        ZTILP (JROF,0)     = 0.
        ZTILP (JROF,KFLEV) = PSPD0(JROF,KFLEV)*ZPISTAR
        ZTILPL(JROF,0)     = 0.
        ZTILPL(JROF,KFLEV) = PSPD0L(JROF,KFLEV)*ZPISTAR
        ZTILPM(JROF,0)     = 0.
        ZTILPM(JROF,KFLEV) = PSPD0M(JROF,KFLEV)*ZPISTAR

      ENDDO

      DO JLEV=1,KFLEV-1
        ZPISTAR = PSITLAH(JLEV)
        DO JROF=KSTART,KPROF
          ZTILP (JROF,JLEV) = 0.5*(PSPD0 (JROF,JLEV  ) +
     &     PSPD0 (JROF,JLEV+1))*ZPISTAR
          ZTILPL(JROF,JLEV) = 0.5*(PSPD0L(JROF,JLEV  ) +
     &     PSPD0L(JROF,JLEV+1))*ZPISTAR
          ZTILPM(JROF,JLEV) = 0.5*(PSPD0M(JROF,JLEV  ) +
     &     PSPD0M(JROF,JLEV+1))*ZPISTAR
        ENDDO
      ENDDO

      DO JLEV=KFLEV,2,-1
        DO JROF=KSTART,KPROF

          ZGD=0.5*((1.-PALPH(JROF,JLEV))**2+1.)*PVC(JLEV)*
     &     PRPP(JROF,JLEV)/(1.- PALPH(JROF,JLEV))
          ZROND  = PSPD0(JROF,JLEV)*PSITLAF(JLEV)/PRE0F(JROF,JLEV)
          ZCORR  = PLNPR(JROF,JLEV)/(1.+ZROND)
          ZGT=PRTR(JROF,JLEV)*(ZCORR*ZROND*PRGTR(JROF,JLEV) - ZGD)
          ZGT2 = ZCORR * PSITLAF(JLEV) * PRTR(JROF,JLEV)/PRE0F(JROF,
     &     JLEV)

          PGPHL (JROF,JLEV-1)= PGPHL (JROF,JLEV)
     &     +ZCORR*PRTL(JROF,JLEV)
     &     +ZGT*PREL(JROF)
     &     -ZGT2*PSPD0L(JROF,JLEV)
          PGPHM (JROF,JLEV-1)= PGPHM(JROF,JLEV)
     &     +ZCORR*PRTM(JROF,JLEV)
     &     +ZGT*PREM(JROF)
     &     -ZGT2*PSPD0M(JROF,JLEV)

          PGRAWL(JROF,JLEV-1)= PGRAWL(JROF,JLEV) + PSVD0L(JROF,JLEV) *
     &     PSIDPHI(JLEV)
          PGRAWM(JROF,JLEV-1)= PGRAWM(JROF,JLEV) + PSVD0M(JROF,JLEV) *
     &     PSIDPHI(JLEV)

        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF

        ZROND = PSPD0(JROF,1) * PSITLAF(1)/PRE0F(JROF,1)
        ZCORR = PLNPR(JROF,1)/(1.+ZROND)
        ZGT   = PRTR(JROF,1)*ZCORR*ZROND*PRGTR(JROF,1)
        ZGT2  = ZCORR * PSITLAF(1) * PRTR (JROF,1)/PRE0F(JROF,1)

        PGPHL (JROF,0)=PGPHL(JROF,1)+ZCORR*PRTL(JROF,1)+ZGT*PREL(JROF)
     &   -ZGT2*PSPD0L(JROF,1)
        PGPHM (JROF,0)=PGPHM(JROF,1)+ZCORR*PRTM(JROF,1)+ZGT*PREM(JROF)
     &   -ZGT2*PSPD0M(JROF,1)

        PGRAWL(JROF,0)=PGRAWL(JROF,1) + PSVD0L(JROF,1)*PSIDPHI(1)
        PGRAWM(JROF,0)=PGRAWM(JROF,1) + PSVD0M(JROF,1)*PSIDPHI(1)

      ENDDO

!     ------------------------------------------------------------------

!*       2.    FINAL TERM COMPUTATION
!              ----------------------

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF

          ZAL   = PALPH(JROF,JLEV)
          Z1AL  = 1. - ZAL
          ZROND = PSPD0(JROF,JLEV)*PSITLAF(JLEV)/PRE0F(JROF,JLEV)
          ZRPRP1= 1./(1.+ZROND)
          ZDELAL= PLNPR(JROF,JLEV) - ZAL
          ZPOMER= 1.+(ZTILP(JROF,JLEV)-ZTILP(JROF,JLEV-1))*PRDELP(JROF,
     &     JLEV)
          ZCLPS = ZAL*ZROND*ZRPRP1*PRGTR(JROF,JLEV)

          ZRT   = PRTR(JROF,JLEV)
          ZRTP  = ZRT*PRGTR(JROF,JLEV)
          ZRTDEL= ZRT*PRDELP(JROF,JLEV)
          ZRTG  = ZRT*(ZCLPS-0.5*Z1AL*PVC(JLEV)*PRPP(JROF,JLEV))
          ZRTG1 = ZAL*ZRPRP1
          ZRTG2 = ZRTG1*ZRT*PSITLAF(JLEV)/PRE0F(JROF,JLEV)

          ZGLNPL           = ZRTP*PREL(JROF) +
     &     ZRTDEL * (ZDELAL *ZTILPL(JROF,JLEV-1) +
     &     ZAL *ZTILPL(JROF,JLEV))
          ZGLNPM           = ZRTP*PREM(JROF) +
     &     ZRTDEL * (ZDELAL *ZTILPM(JROF,JLEV-1) +
     &     ZAL *ZTILPM(JROF,JLEV))
          ZGPFL            = PGPHL(JROF,JLEV)+ZRTG* PREL(JROF) + ZRTG1*
     &     PRTL(JROF,JLEV)  -ZRTG2*PSPD0L(JROF,JLEV)
          ZGPFM            = PGPHM(JROF,JLEV)+ZRTG* PREM(JROF) + ZRTG1*
     &     PRTM(JROF,JLEV)  -ZRTG2*PSPD0M(JROF,JLEV)
          PSGRTL(JROF,JLEV) = ZGPFL*ZPOMER + ZGLNPL
          PSGRTM(JROF,JLEV) = ZGPFM*ZPOMER + ZGLNPM

        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GNHGRP


