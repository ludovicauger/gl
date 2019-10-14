!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACCH_HANA(KIDIA,KFDIA,KLON,KNCHEM,PT,PAPRSF,PHNM,PQM,PVSED,PHRAT,&
 & PART_HNO3,PART_H2O,PART_HCl,PART_HBr,PART_HNO3sl,PART_H2Os, &
 & PAREAD_NAT,PAREAD_ICE,PAREAD_SUL)



!     Sujet.
!     ------

!**   Interface.
!     ----------
!        *CALL* *ACCH_HANA*

!     Externes.
!     ---------
!       ACCH_HETE
!       ACCH_HDEN

!     Methode.
!     --------

!     Auteur.
!     -------
!        00-08, H. Teyssedre, V.-H. Peuch, code MOCAGE

!     Modifications.
!     --------------
!        10-04, H. Teyssedre, D. Saint-Martin, version ARPEGE-Climat
!        10-11, H. Teyssedre,  prise en compte des variations de NDROP
!        12-03, H. Teyssedre, suppression des CDLOCK
!        12-11, M. Michou, add of chemical diagnostics
!        16-03, M. Michou optimization
!        16-10, D. StMartin, min NDROP
!        18-09, M. Michou, routine adapted from ARPEGE-Climat 6.3 to ARPIFS cy 46
!--------------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCST,   ONLY : RPI
USE ARPCLIM_CHEM_MODULE,  ONLY : JPCHEM_NKH, JPH2O, JPHNO3, JPH2SO4, JPHCl, JPHBr, JPHOCl, JPHOBr, &
 &                    JPClONO2, JPN2O5, JPPSC, JPNDROP, &
 &                    R, SIGMA, A1, B1, C1, D1, A2, B2, C2, D2, QN, QS, KN, &
 &                    KS, BNRE

IMPLICIT NONE

! -- ARGUMENTS
INTEGER(KIND=JPIM), INTENT(IN)    :: KIDIA                   ! START OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN)    :: KFDIA                   ! END OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN)    :: KLON                    ! HORIZONTAL DIMENSION
INTEGER(KIND=JPIM), INTENT(IN)    :: KNCHEM                  ! NUMBER OF CHEMICAL SPECIES 
REAL(KIND=JPRB),    INTENT(IN)    :: PT(KLON)                ! TEMPERATURE
REAL(KIND=JPRB),    INTENT(IN)    :: PAPRSF(KLON)
REAL(KIND=JPRB),    INTENT(IN)    :: PHNM(KLON)              ! NUMBER OF AIR MOLECULES (MOLEC./CM**2)
REAL(KIND=JPRB),    INTENT(INOUT) :: PQM(KLON,KNCHEM)         ! 3D-FIELDS OF CHEMICAL SPECIES (VOLUMIC MIXING RATIOS)
REAL(KIND=JPRB),    INTENT(OUT)   :: PVSED(KLON)             !
REAL(KIND=JPRB),    INTENT(OUT)   :: PHRAT(KLON,JPCHEM_NKH)  !
REAL(KIND=JPRB),    INTENT(OUT)   :: PART_HNO3(KLON)         ! FRACTION OF GASEOUS HNO3 (BETWEEN 0 AND 1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PART_H2O(KLON)          ! FRACTION OF GASEOUS H2O (BETWEEN 0 AND 1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PART_HCl(KLON)          ! FRACTION OF GASEOUS HCl (BETWEEN 0 AND 1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PART_HBr(KLON)          ! FRACTION OF GASEOUS HBr (BETWEEN 0 AND 1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PART_HNO3sl(KLON)       ! FRACTION OF NON-SEDIMENTED HNO3 (BETWEEN 0 AND 1)
REAL(KIND=JPRB),    INTENT(OUT)   :: PART_H2Os(KLON)         ! FRACTION OF NON-SEDIMENTED H2O (BETWEEN 0 AND 1)
REAL(KIND=JPRB),    INTENT(OUT),OPTIONAL   :: PAREAD_NAT(KLON) ! SURFACE AERA DENSITY OF NAT 
REAL(KIND=JPRB),    INTENT(OUT),OPTIONAL   :: PAREAD_ICE(KLON) ! SURFACE AERA DENSITY OF ICE 
REAL(KIND=JPRB),    INTENT(OUT),OPTIONAL   :: PAREAD_SUL(KLON) ! SURFACE AERA DENSITY OF SULFATE 

! -- LOCAL VARIABLES
  integer(kind=JPIM) :: i, ilon
  real (kind=JPRB) :: a, b, det, msb,mnb,mnf,msf,pref
  real (kind=JPRB) :: pi,amu,qh2o,qhno3,t,pn0t,zmt,zbt,zhno3eq,pn
  real (kind=JPRB) :: hno3s,zh2oeq,ph2o,h2os,qh2so4,c,xsb,wts,tf
  real (kind=JPRB) :: tt,tr,pr,hsb,xnb,hnb,phi,wsf,wnf,vliq,rmode
  real (kind=JPRB) :: ph2o0,qhcl,phcl1,sclono2,shocl,rpart,rhopart
  real (kind=JPRB) :: ynre,shapek,PVSEDsol
  real (kind=JPRB) :: mh2so4c, bh2so4, ph2so4, muh2so4

  real (kind=JPRB) :: k1(KLON), k2(KLON), k3(KLON), &
&                     k4(KLON), k5(KLON), k6(KLON), &
&                     k7(KLON), k8(KLON), k9(KLON)  

  real (kind=JPRB) , allocatable :: PART_HNO3l(:),PART_HNO3s(:)
  real (kind=JPRB) , allocatable :: dens(:),ns(:)
  real (kind=JPRB) , allocatable :: pn0(:),phcl0(:)
  real (kind=JPRB) , allocatable :: pw(:),ms(:),mn(:),ws(:),wn(:)
  real (kind=JPRB) , allocatable :: hhcl(:),hhocl(:),hhobr(:)
  real (kind=JPRB) , allocatable :: hclono2(:),hhbr(:),tice(:)
  integer (kind=JPIM) , allocatable :: lnat(:),lice(:),condliq(:)

! CONVENTION: arrays denoted with a suffix do not represent
! the suffix-phase but the gas-phase minus the suffix-phase,
!  e.g. PART_HNO3s is HNO3_gas - HNO3_solid

!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!     ajouts jpl 2000
!ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  real (kind=JPRB) , allocatable :: aw(:)
  real (kind=JPRB) , allocatable :: wt(:), mh2so4(:)
  real (kind=JPRB) :: m, y1, y2, bigx

  real (kind=JPRB) , allocatable :: rmean(:)
  real (kind=JPRB) , allocatable :: aliq(:)

  real (kind=JPRB) :: nnat_small_max, vnat_small_max
  real (kind=JPRB) , allocatable :: nnats(:)
  real (kind=JPRB) , allocatable :: nnatl(:)
  real (kind=JPRB) :: rnats, rnatl
  real (kind=JPRB) , allocatable :: anat(:) 
  real (kind=JPRB) :: vnat, vnatl

  real (kind=JPRB) , allocatable :: nice(:)
  real (kind=JPRB) :: rice
  real (kind=JPRB) , allocatable :: aice(:)
  real (kind=JPRB) :: vice

!     sedimentation
  
  real (kind=JPRB) :: rhoair, rhoice, rhonat
  real (kind=JPRB) :: netha, lambda, lambda0, nre, us, cdnre2
  real (kind=JPRB) :: tcel

  logical :: pscliq, pscnat, pscice

  integer (kind=JPIM) :: index
  real (kind=JPRB) :: cnst1,cnst2,cnst3,cnst4
  real (kind=JPRB) :: wtsm40,a_2,a_3,t2,t3,wt2
  real (kind=JPRB) :: x__,x__1,x__2,x__3,x__4,x__5,x__6
  real (kind=JPRB), dimension(KLON) :: t_, msb_, mnf_, msf_, hnb_ , hsb_

REAL(KIND=JPRB), PARAMETER :: ZMIN_NDROP = 0.01_JPRB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "acch_hete.intfb.h"
#include "acch_hden.intfb.h"

! CHECK RELIABILITY OF INPUT ARGUMENTS.
IF (LHOOK) CALL DR_HOOK('ACCH_HANA',0,ZHOOK_HANDLE)
      
  allocate (PART_HNO3l(KLON))
  allocate (PART_HNO3s(KLON))
  allocate (dens(KLON))
  allocate (ns(KLON))
  allocate (pn0(KLON))
  allocate (phcl0(KLON))
  allocate (pw(KLON))
  allocate (ms(KLON))
  allocate (mn(KLON))
  allocate (ws(KLON))
  allocate (wn(KLON))
  allocate (hhcl(KLON))
  allocate (hhocl(KLON))
  allocate (hhobr(KLON))
  allocate (hclono2(KLON))
  allocate (hhbr(KLON))
  allocate (tice(KLON))
  allocate (lnat(KLON))
  allocate (lice(KLON))
  allocate (condliq(KLON))
  allocate (aw(KLON))
  allocate (wt(KLON))
  allocate (mh2so4(KLON))
  allocate (rmean(KLON))
  allocate (aliq(KLON))
  allocate (nnats(KLON))
  allocate (nnatl(KLON))
  allocate (anat(KLON))
  allocate (nice(KLON))
  allocate (aice(KLON))

!     choix du schema de psc:

!     pscliq = true : autoriser les aerosols liquides
!     pscnat = true : autoriser le nat
!     pscice = true : autoriser la glace

pscliq = .true.
pscnat = .true.
pscice = .true.

! ndrop : densite d'aerosols liquides (cm-3)

nnat_small_max  = 1.        ! densite maximale de nat (cm-3)
rnats           = 0.5e-4    ! rayon du small mode de nat (cm)
rnatl           = 6.5e-4    ! rayon du large mode de nat (cm)

rice = 10.e-4               ! rayon de la glace

!     initialisations

pi = 2.*asin(1.0)
pref = 101325.
amu  = 1.66e-24
vnat = 0.
vnatl= 0.
vice = 0.

rmean(kidia:kfdia)      = 0.
aliq(kidia:kfdia)       = 0.
lnat(kidia:kfdia)       = 0
nnats(kidia:kfdia)      = 0.
nnatl(kidia:kfdia)      = 0.
anat(kidia:kfdia)       = 0.
lice(kidia:kfdia)       = 0
nice(kidia:kfdia)       = 0.
aice(kidia:kfdia)       = 0.
PVSED(kidia:kfdia)      = 0.
condliq(kidia:kfdia)    = 0
PART_HNO3(kidia:kfdia)  = 1.
PART_HNO3l(kidia:kfdia) = 1.
PART_HNO3s(kidia:kfdia) = 1.
PART_HNO3sl(kidia:kfdia)= 1.
PART_H2O(kidia:kfdia)   = 1.
PART_H2Os(kidia:kfdia)  = 1.
PART_HCl(kidia:kfdia)   = 1.
PART_HBr(kidia:kfdia)   = 1.
PAREAD_NAT(kidia:kfdia) = 0.
PAREAD_ICE(kidia:kfdia) = 0.
PAREAD_SUL(kidia:kfdia) = 0.


do ilon = KIDIA,KFDIA
   qh2o = MAX(PQM(ilon,JPH2O)/PHNM(ilon), 1.E-7_JPRB)
   pw(ilon) = qh2o*PAPRSF(ilon)/PREF
   pw(ilon) = min(pw(ilon),2.e-1/PREF)
   pw(ilon) = max(pw(ilon),2.e-3/PREF)
   tice(ilon) = 2668.70/(10.4310-(log(pw(ilon))+log(760.0))/log(10.0))

   qhno3 = MAX(PQM(ilon,JPHNO3)/PHNM(ilon), 1.e-12_JPRB)
   pn0(ilon)= qhno3*PAPRSF(ilon)/PREF
enddo

!     traitement des aerosols solides

!     traitement du nat
if (pscnat) then

  cnst1 = 4./3.*RPI*rnats**3.
  cnst2 = 4./3.*RPI*rnatl**3.
  cnst3 = 4*RPI*rnats**2
  cnst4 = 4*RPI*rnatl**2

  do ilon = KIDIA,KFDIA
     t = min(max(185._JPRB,PT(ilon)),273._JPRB)
     pn0t = pn0(ilon)*PREF/100.*0.75
     zmt = -2.7836 - 0.00088*t
     zbt = 38.9855 - 11397.0/t + 0.009179*t
     zhno3eq = 10.0**(zmt*log10(pw(ilon)*PREF/100.*0.75) + zbt)
     if (pn0t/zhno3eq >= 1.) then
        lnat(ilon) = 1
        pn = zhno3eq/(0.75*PREF/100.)
        hno3s = (pn0(ilon) - pn)*PREF*PHNM(ilon)/PAPRSF(ilon)
        hno3s = max(hno3s,0._JPRB)

        !              volume de nat condense

        vnat = hno3s*amu*117./1.35

        !              volume maximal du small mode

        vnat_small_max = nnat_small_max * cnst1

        !              densite de nat (cm-3) pour les deux modes

        if (vnat > vnat_small_max) then
           nnats(ilon) = nnat_small_max
           nnatl(ilon) = (vnat - vnat_small_max) / cnst2
           vnatl = vnat - vnat_small_max
        else
           nnats(ilon) = vnat / cnst1
           nnatl(ilon) = 0.
           vnatl = 0.
        end if

        !              surface du nat

        anat(ilon) = nnats(ilon)*cnst3 + nnatl(ilon)*cnst4

        !              PART_HNO3s: part en phase gazeuse

        PART_HNO3s(ilon) = 1.0 - (pn0(ilon)-pn)/pn0(ilon)
        PART_HNO3s(ilon) = max(PART_HNO3s(ilon),0.0_JPRB)
        PART_HNO3s(ilon) = min(PART_HNO3s(ilon),1._JPRB)

        !              PART_HNO3sl: part non sedimentee 
        !                          (gaz + petit mode de nat)

        PART_HNO3sl(ilon) = 1.0 - (pn0(ilon)-pn)*vnatl/vnat/pn0(ilon)
        PART_HNO3sl(ilon) = max(PART_HNO3sl(ilon),0.0_JPRB)
        PART_HNO3sl(ilon) = min(PART_HNO3sl(ilon),1._JPRB)
     endif
  enddo
endif

!    traitement de la glace

if (pscice) then
   do ilon = KIDIA,KFDIA
      t = min(max(185._JPRB,PT(ilon)),273._JPRB)
      if (t <= tice(ilon)) then
         lice(ilon) = 1
         lnat(ilon) = 0
         anat(ilon) = 0.
         zh2oeq = 10.0**(-2668.7/t + 10.4310)
         ph2o = zh2oeq/760.0
         h2os = max(pw(ilon) - ph2o,0._JPRB)*PREF*PHNM(ilon)/PAPRSF(ilon)

!              volume de glace condensee

         vice = h2os*amu*18./0.928

!              densite de glace (cm-3)

         nice(ilon) = vice/(4./3.*RPI*rice**3.)

!              surface de la glace

         aice(ilon) = nice(ilon)*4*RPI*rice**2

!              PART_H2O: part en phase gazeuse

         PART_H2O(ilon) = 1.0 - max(pw(ilon)-ph2o,0._JPRB)/pw(ilon)
         PART_H2O(ilon) = max(PART_H2O(ilon),0._JPRB)
         PART_H2O(ilon) = min(PART_H2O(ilon),1._JPRB)
         PART_H2Os(ilon) = PART_H2O(ilon) 

!              on retire hno3 de la phase gazeuse sous forme de nat

         zmt = -2.7836 - 0.00088*t
         zbt = 38.9855 - 11397.0/t + 0.009179*t
         zhno3eq = 10.0**(zmt*log10(pw(ilon)*PART_H2O(ilon)*PREF/100.*0.75)+ zbt)
         pn = zhno3eq/(0.75*PREF/100.)

!              PART_HNO3s: part en phase gazeuse

         PART_HNO3s(ilon) = 1.0 - (pn0(ilon)-pn)/pn0(ilon)
         PART_HNO3s(ilon) = max(PART_HNO3s(ilon),0.0_JPRB)
         PART_HNO3s(ilon) = min(PART_HNO3s(ilon),1._JPRB)
         PART_HNO3sl(ilon) = PART_HNO3s(ilon)
      endif
   enddo
endif

!     traitement des aerosols liquides

if (pscliq) then
   do ilon = KIDIA,KFDIA
      condliq(ilon) = 1
      t = max(max(185._JPRB,PT(ilon)),max(tice(ilon)-3.0,185._JPRB))
      t_(ilon) = t
      qh2o = PQM(ilon,JPH2O)*PART_H2O(ilon)/PHNM(ilon)
      pw(ilon) = qh2o*PAPRSF(ilon)/PREF
      pw(ilon) = min(pw(ilon),2.e-1/PREF)
      pw(ilon) = max(pw(ilon),2.e-3/PREF)

      qh2so4 = max(PQM(ilon,JPH2SO4)/PHNM(ilon),1.e-18_JPRB)
      ns(ilon) = PAPRSF(ilon)*qh2so4/8.314/t

      qhno3 = PQM(ilon,JPHNO3)*PART_HNO3s(ilon)/PHNM(ilon)
      pn0(ilon)= PAPRSF(ilon)/PREF*qhno3
      IF ( pn0(ilon) == 0.) THEN
         condliq(ilon)=0
      ENDIF

      !         aerosols binaires h2so4/h2o 

      a = ks(3) + ks(4)/t
      b = ks(1) + ks(2)/t
      c = ks(5) + ks(6)/t + ks(7)*log(t) - log(pw(ilon))

      det = b*b - 4.*a*c

      if (det > 0.) then
         xsb = (-b - sqrt(det))/(2.*a)
         msb = 55.51*xsb/(1.0 - xsb)
      else
         msb = 0.
         condliq(ilon) = 0
      end if
      msb_(ilon) = msb

      ms(ilon) = msb
      ws(ilon) = msb*0.098076/(1.0 + msb*0.098076)

      mn(ilon) = 0.0
      wn(ilon) = 0.0

      !           pression saturante de h2so4
      
      !           d'apres ayers et al., grl, 1980
      !           et giauque et al., j. am. chem. soc., 1960

      wts = max(41._JPRB, ws(ilon)*100.)
      wtsm40 = wts - 40.
      muh2so4 = 4.184*(1.514e4 - 286.*(wtsm40)   &
 &            + 1.08*(wtsm40)*(wtsm40)           &
 &            - 3941./(wtsm40)**0.1)

      !        pression saturante en atmosphere

      ph2so4 = exp(-10156./t + 16.2590 - muh2so4/(8.314*t)) 

      ! Tests sur les variables pour eviter la division par zero

      if (    qh2so4*PAPRSF(ilon)/PREF <= ph2so4     .or.    &
 &            (kn(3)+kn(4)/t) == 0.  ) then
         ms(ilon) = 0.
         ws(ilon) = 0.
         condliq(ilon) = 0
      endif
   enddo
           
   do ilon = KIDIA,KFDIA
      t = t_(ilon)

      !         aerosols ternaires hno3/h2so4/h2o

      if (condliq(ilon) == 1 .and. t < 215.) then

         tf = t
         tt = r*tf*ns(ilon)
         tr = 1.0e4/tf-43.4782608
         pr = log(pw(ilon))+18.4

         hsb = qs(1)+qs(2)*tr**2+(qs(3)+qs(4)*tr+qs(5)*tr**2   &
 &            +qs(6)*tr**3)*pr + (qs(7)+qs(8)*tr+qs(9)*tr**2)  &
 &            *pr**2+qs(10)*tr*pr**3
         hsb = exp(hsb)
         xnb = 1.0/(2.0*(kn(3)+kn(4)/tf))*(-kn(1)-kn(2)/tf-    &
 &            ((kn(1)+kn(2)/tf)**2-4.0*(kn(3)+kn(4)/tf)        &
 &            *(kn(5)+kn(6)/tf +kn(7)*log(tf)                  &
 &            -log(pw(ilon))))**0.5)
         mnb = 55.51*xnb/(1.0-xnb)
         hnb = qn(1)+qn(2)*tr**2+(qn(3)+qn(4)*tr+qn(5)*tr**2   &
 &            +qn(6)*tr**3)*pr + (qn(7)+qn(8)*tr+qn(9)*tr**2)  &
 &            *pr**2+qn(10)*tr*pr**3
         hnb = exp(hnb)

         msb = msb_(ilon)
         a = (tt*hnb*mnb**2 - tt*hsb*mnb*msb - 2.0*mnb**2*msb  &
 &            + mnb*msb**2 + hnb*mnb*msb*pn0(ilon)             &
 &           - hsb*msb**2*pn0(ilon))/(mnb**2 - mnb*msb)
         b = msb*(-2.0*tt*hnb*mnb+tt*hsb*msb+mnb*msb           &
 &          -hnb*msb*pn0(ilon))/(mnb-msb)
         c = (tt*hnb*mnb*msb**2)/(mnb - msb)

         a_2 = a*a ; a_3 = a_2*a
         phi = atan(sqrt( max(4.0*(a_2-3.0*b)**3-(-2.0*a_3+9.0*a*b   &
 &                       -27.0*c)**2,0._JPRB))/(-2.0*a_3+9.0*a*b-27.0*c) )
         if (phi < 0.) then
            phi = phi + RPI
         endif

         msf = -1.0/3.0*(a+2.0*sqrt(a**2-3.0*b)*cos((RPI+phi)/3.0))
         msf = max(msf,0._JPRB)            

         mnf = mnb*(1.0-msf/msb)
         mnf = max(mnf,0._JPRB)

         if (msf == 0.   .or.   pn0(ilon) == 0.) then
            condliq(ilon)=0
            ms(ilon)=0.
            ws(ilon)=0.
         endif
         mnf_(ilon) = mnf
         msf_(ilon) = msf
         hnb_(ilon) = hnb
         hsb_(ilon) = hsb

      endif
   enddo

   do ilon = KIDIA,KFDIA
      t = t_(ilon)
      if (condliq(ilon) == 1 .and. t < 215.) then
         mnf = mnf_(ilon)
         msf = msf_(ilon)
         hnb = hnb_(ilon)
         hsb = hsb_(ilon)

         pn = mnf/(hnb*mnf/(mnf+msf)+hsb*msf/(mnf+msf))
         wsf = msf*0.098076/(1.0+msf*0.098076+mnf*0.063012)
         wnf = mnf*0.063012/(1.0+msf*0.098076+mnf*0.063012)

         ms(ilon) = msf        
         mn(ilon) = mnf
         ws(ilon) = wsf
         wn(ilon) = wnf

         ! PART_HNO3l: part en phase gazeuse

         PART_HNO3l(ilon) = 1.0 - (pn0(ilon)-pn)/pn0(ilon)
         PART_HNO3l(ilon) = min(PART_HNO3l(ilon),1._JPRB)

      endif

      ! dilution minimale de h2so4: 0.5%

      ws(ilon) = max(ws(ilon), 0.005_JPRB)
   enddo

   !   densite des aerosols ternaires (g/cm3)
   call ACCH_HDEN(KIDIA,KFDIA,KLON,ws,wn,PT,dens)
   
   !      total specific liquid aerosol volume (dimensionless)
    x__ = log(sigma) ; x__ = x__*x__

   do ilon = KIDIA,KFDIA
     if (condliq(ilon) == 1) then
       vliq = ns(ilon)*98.076e-6/ws(ilon)/dens(ilon)
 
!           liquid aerosol radius and surface area

!           rmean=mean radius of liquid droplets (units = cm)
!           this varies with the total liquid volume per unit volume of air
!           (called vliq in main program).  rmean can be calculated
!           from vliq using
!
!           rmean=rmode*exp(0.5*(log(sigma))**2), where
!
!           rmode=(3.0*vliq/(4.*RPI*ndrop)*
!                 exp(-9.0/2.0*(log(sigma)**2)))**(1./3.)
!
!           ndrop=number of droplets per cm3 air
!           sigma=width of lognormal (use sigma=1.8).

       rmode=(3.0*vliq/(4.*RPI*max(PQM(ilon,JPNDROP),ZMIN_NDROP))*exp(-4.5*x__))**(1./3.)
       rmean(ilon)=rmode*exp(0.5*x__)

       aliq(ilon)=4.0*RPI*rmode*rmode*max(PQM(ilon,JPNDROP),ZMIN_NDROP)*exp(2.0*x__)

!           the solubility of hcl

!           hhcl est calcule directement a partir de jpl 2000,
!           lui-meme utilisant carslaw et al., j. phys. chem., 1995.
!           l'ensemble des calculs suppose un aerosol binaire:
!           la molalite de h2so4 (wt) est donc recalculee dans
!           ces conditions.

       t = max(PT(ilon),max(tice(ilon)-3.0,185._JPRB)) ; t2 = t*t ; t3 = t2*t

       !  ph2o0 : saturation water vapor pressure, hpa

       ph2o0 = exp(18.452406985 - 3505.1578807/t - 330918.55082/t2 + 12725068.262/t3)

       !  aw : water activity
       aw(ilon) = pw(ilon)*PREF/100./ph2o0
       aw(ilon) = min(aw(ilon), 1._JPRB)

       if (aw(ilon) <= 0.05) then
          index = 1
       else if (aw(ilon) < 0.85) then
          index = 2
       else
          index = 3
       endif
       y1 = a1(index)*aw(ilon)**b1(index) + c1(index)*aw(ilon) + d1(index)
       y2 = a2(index)*aw(ilon)**b2(index) + c2(index)*aw(ilon) + d2(index)

       !  m: h2so4 molality, mol/kg

       m = y1 + (t - 190.)*(y2 - y1)/70.

       !  wt: h2so4 weight percentage, %

       wt(ilon) = 9800.*m/(98.*m + 1000.)
       wt(ilon) = max(wt(ilon), 0.5_JPRB)

       !  mh2so4: h2so4 molarity, mol l-1

       mh2so4(ilon) = dens(ilon)*wt(ilon)/9.8

       bigx = wt(ilon)/(wt(ilon) + (100. - wt(ilon))*98./18.)

       hhcl(ilon) = (0.094 - 0.61*bigx + 1.2*bigx*bigx) * exp(-8.68 + (8515. - 10718.*(bigx**0.7))/t)

       !  phcl1 : pression de hcl restant en phase gazeuse
       !  ns/ms : kilogrammes (litres) d'eau par metre cube 

       qhcl = MAX(PQM(ilon,JPHCl)/PHNM(ilon), 1.E-15_JPRB)
       IF (qhcl == 0.) THEN
          condliq(ilon)=0
       else
           
         phcl0(ilon) = qhcl*PAPRSF(ilon)/PREF

         phcl1 = (phcl0(ilon)/(r*t)) / (1./(r*t) + hhcl(ilon)*ns(ilon)/ms(ilon)) 

         PART_HCl(ilon) = 1.0-(phcl0(ilon)-phcl1)/phcl0(ilon)
         PART_HCl(ilon) = max(PART_HCl(ilon),0.0_JPRB)
         PART_HCl(ilon) = min(PART_HCl(ilon),1._JPRB)

!           the solubility of clono2

!           on peut negliger la diminution de la concentration
!           en phase gazeuse.

         sclono2 = 0.306 + 24./t     ! sclono2 : setchenow coefficient m-1

         hclono2(ilon) = 1.6e-6*exp(4710./t) * exp(-sclono2*mh2so4(ilon)) ! hclono2 : shi et al., m atm-1

!           the solubility of hocl

!           hhocl d'apres jpl 2000 (shi et al.)
!           on peut negliger la diminution de la concentration
!           en phase gazeuse.

         shocl = 0.0776 + 59.18/t       ! shocl : setchenow coefficient m-1

         hhocl(ilon) = 1.91e-6*exp(5862.4/t) * exp(-shocl*mh2so4(ilon)) ! hhocl : shi et al.

!           the solubility of hobr

!           hhobr d'apres waschewsky and abbatt, j. phys. chem. a,
!           5312-5320, 1999.
!           on peut negliger la diminution de la concentration
!           en phase gazeuse.

         hhobr(ilon) = 4.6e-4*exp(4.5e3/t) 

!           the solubility of hbr

!           hhbr d'apres kleffmann et al., j. phys. chem. a,
!           8489-8495, 2000. attention a l'erreur typographique
!           contenue dans la version imprimee de l'article
!           (m3 = - 4.445 imprime au lieu de m3 = + 4.445)

         wt2 = wt(ilon)*wt(ilon)
         mh2so4c = -1.977e-4*wt2 -2.096e-2*wt(ilon) + 4.445
         bh2so4  = -8.979e-5*wt2 +2.141e-2*wt(ilon) - 6.067

         hhbr(ilon) = 10.**(mh2so4c*1000./t + bh2so4)
       endif
     endif
   enddo
endif

!     surface totale des psc
    
!         do ilon = 1,KLON
!            surfarea(ilon) = aliq(ilon)
!     $                       + anat(ilon)*lnat(ilon)      
!     $                       + aice(ilon)*lice(ilon)      
!         end do

!     partition totale de hno3

do ilon = KIDIA,KFDIA
   PART_HNO3(ilon) = PART_HNO3l(ilon)*PART_HNO3s(ilon)
   PART_HNO3(ilon) = max(PART_HNO3(ilon), 0._JPRB)
   PART_HNO3(ilon) = min(PART_HNO3(ilon), 1._JPRB)
end do

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!     sedimentation
!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

rhoice   = 0.928*1000.0
rhonat   = 1.350*1000.0

do ilon = KIDIA,KFDIA
   if (lice(ilon) == 1 .or. lnat(ilon) == 1) then

      t = PT(ilon)

      rpart = (lice(ilon)*rice + lnat(ilon)*rnatl)*1.e-2
      rpart = min(rpart,535.e-6_JPRB)

      if (rpart >= 0.5e-6) then

         rhopart = lice(ilon)*rhoice + lnat(ilon)*rhonat
         rhoair=(PHNM(ilon)*28.97/6.022e23)*1000.0

         tcel = t - 273.15
         netha = (1.718 + 0.0049*tcel-1.2e-5*tcel*tcel)*1.e-5

         cdnre2 = 32.0*(rpart)**3*(rhopart-rhoair)*rhoair*9.80665/(3.0*(netha)**2)

         !     pruppacher and klett 1998

         x__1 = log(cdnre2)
         x__2 = x__1 * x__1
         x__3 = x__1 * x__2
         x__4 = x__1 * x__3
         x__5 = x__1 * x__4
         x__6 = x__1 * x__5
         ynre = bnre(0)+bnre(1)*x__1  &
 &                     +bnre(2)*x__2  &
 &                     +bnre(3)*x__3  &
 &                     +bnre(4)*x__4  &
 &                     +bnre(5)*x__5  &
 &                     +bnre(6)*x__6            
         nre = exp(ynre)

         if (nre >= 1.e-2) then

            !     big particles
            !    (1.e-2 < reynolds number < 300)
            !    (10.0  < radius  < 535 microns)

            PVSED(ilon) = netha*nre/(2*rhoair*rpart)

         else

            !     small particules
            !     (1.e-6 < reynolds number < 1.e-2)
            !     (0.5   < radius     < 10 microns)

            !     lambda0 : libre parcours moyen (m) a 1013.25 hpa
            !               et 293.15k. voir pruppacher and klett
            !               page 416.

            lambda0 = 6.6e-8
            lambda  = lambda0*(PREF/PAPRSF(ilon))*(t/293.15)
 
            us = 2.0*rpart*rpart*9.80665*(rhopart-rhoair)/(9.0*netha)

            !     solid particles:

            !     niels larsen - 1991
            !     columnar or elipsoid shape
            !     with a shape factor of 1.2 (shapek)

            shapek = 1.2

            x__ = lambda/rpart
            PVSEDsol = us/shapek*(1.0+1.246*x__+0.42*x__*exp(-0.87/x__))

            PVSED(ilon) = PVSEDsol
         endif
      endif
   endif
enddo

!     only the parameters that are needed in 'acch_hete' are 
!     included in the variable list.  output variables should
!     be included in the list as needed!

call ACCH_HETE(KIDIA,KFDIA,KLON,KNCHEM,aw,PT,PAPRSF,PHNM,PQM,ws, &
 &         hhcl,hhocl,hhobr,hclono2,hhbr,                 &
 &         rice,nice,rnats,rnatl,nnats,nnatl,             &
 &         aliq,rmean,condliq,lnat,lice,                  &
 &         k1,k2,k3,k4,k5,k6,k7,k8,k9,wt)

DO I=KIDIA,KFDIA
   PHRAT(I,1)=k1(I)
   PHRAT(I,2)=k2(I)
   PHRAT(I,3)=k3(I)
   PHRAT(I,4)=k4(I)
   PHRAT(I,5)=k5(I)
   PHRAT(I,6)=k6(I)
   PHRAT(I,7)=k7(I)
   PHRAT(I,8)=k8(I)
   PHRAT(I,9)=k9(I)
ENDDO
!      DO I=KIDIA,KFDIA
!       DO J=1,9
!        PHRAT(I,J)=0.
!       ENDDO
!      ENDDO

!  diagnostic d'occurence des PSC et de leur type

DO i=KIDIA,KFDIA
  PQM(i,JPPSC)=0.
  if (lnat(i) == 1) PQM(i,JPPSC)=1.0*PHNM(i)
  if (lice(i) == 1) PQM(i,JPPSC)=2.0*PHNM(i)
  PAREAD_NAT(i) = anat(i)*lnat(i)
  PAREAD_ICE(i) = aice(i)*lice(i)
  PAREAD_SUL(i) = aliq(i) 
ENDDO

  deallocate (PART_HNO3l)
  deallocate (PART_HNO3s)
  deallocate (dens)
  deallocate (ns)
  deallocate (pn0)
  deallocate (phcl0)
  deallocate (pw)
  deallocate (ms)
  deallocate (mn)
  deallocate (ws)
  deallocate (wn)
  deallocate (hhcl)
  deallocate (hhocl)
  deallocate (hhobr)
  deallocate (hclono2)
  deallocate (hhbr)
  deallocate (tice)
  deallocate (lnat)
  deallocate (lice)
  deallocate (condliq)
  deallocate (aw)
  deallocate (wt)
  deallocate (mh2so4)
  deallocate (rmean)
  deallocate (aliq)
  deallocate (nnats)
  deallocate (nnatl)
  deallocate (anat)
  deallocate (nice)
  deallocate (aice)

IF (LHOOK) CALL DR_HOOK('ACCH_HANA',1,ZHOOK_HANDLE)
END SUBROUTINE ACCH_HANA
