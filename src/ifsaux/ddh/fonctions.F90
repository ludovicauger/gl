subroutine cin_cape(klev,pt,pqv,pp,pcin,pcape,klc,klfc,klnb,kcloud,pthetae_top,pprec)
! --------------------------------------------------------------
! **** *cin_cape* Compute CIN, CAPE, and vertical location of clouds.
! --------------------------------------------------------------
! Subject:
! Method:
!   Ascents will be computed starting from each level of the input profile.
!   The parcel is raised from its level of origin LO to the level of condensation LC,
!   then to its level of free convection LFC (the parcel becomes buoyant),
!   then to the level of neutral buoyancy LNB, where the the parcel becomes unbuoyant.
!   All computations are done without any entrainment of environmental air.
! Externals:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! In input:
!   klev: number of levels.
!   pt: temperature (K).
!   pqv: specific humidity (no dim).
!   pp: pressure (Pa).
! WARNING: pressure values are supposed to icrease from pp(1) to pp(klev).
! In output:
!   pcin (J/kg): CIN, Convection INhibition,
!          massic energy to raise the parcel from
!          LO to LC then to LFC (see above).
!          Only negative terms are cumulated.
!   pcape (J/kg): CAPE, Convection Available Potential Energy,
!          massic energy  provided by the raise of the parcel
!          from LFC to LNB (see above).
!          Only positive terms are cumulated.
!   klc(jlev) LC of the parcel raised from jlev.
!   klfc(jlev) LFC of the parcel raised from jlev.
!   klnb(jlev) LNB of the parcel raised from jlev.
!   kcloud: 1 if convective cloud at this level,
!           2 if "near saturation" cloud at this level,
!           0 if no cloud at this level.
!           If both convective and "near saturation" are present, the ouput is 1.
!   pthetae_top (K): array receiving the potential temperature of the parcel raised up to the LNB.
!   pprec (kg/m2): precipitations cumulated over all ascents.
! --------------------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM ,JPRB
use const_ther, only: rg,rtt
implicit none
INTEGER(KIND=JPIM) :: IPOS
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JLEV1
LOGICAL :: LLDEBUG
LOGICAL :: LLbuoy
LOGICAL :: LLSAT
REAL(KIND=JPRB) :: ZDLOG
REAL(KIND=JPRB) :: Zbuoy
REAL(KIND=JPRB) :: Zbuoy_PREC
REAL(KIND=JPRB) :: ZPREC
REAL(KIND=JPRB) :: ZPRESS
REAL(KIND=JPRB) :: ZQS
REAL(KIND=JPRB) :: ZQV
REAL(KIND=JPRB) :: ZQV1,ZQV2
REAL(KIND=JPRB) :: ZRT
REAL(KIND=JPRB) :: ZT,zretained,zadd
REAL(KIND=JPRB) :: ZT1,ZT2,zql,zqi,zqc,tv,thetav,thetavl,thetal_KE,trho
INTEGER(KIND=JPIM) :: KLEV
REAL(KIND=JPRB) :: PPREC
REAL(KIND=JPRB) pt(klev)
REAL(KIND=JPRB) pqv(klev)
REAL(KIND=JPRB) pp(klev)
REAL(KIND=JPRB) pcin(klev)
REAL(KIND=JPRB) pcape(klev)
INTEGER(KIND=JPIM) klc(klev)
INTEGER(KIND=JPIM) klfc(klev)
INTEGER(KIND=JPIM) klnb(klev)
INTEGER(KIND=JPIM) kcloud(klev)
REAL(KIND=JPRB) pthetae_top(klev)
REAL(KIND=JPRB) qs,r_hum,t_evol_ad_hum,theta,t_evol_ad_seche
!
!-------------------------------------------------
! Default initializations.
!-------------------------------------------------
!
lldebug=.false.
!
!-------------------------------------------------
! zretained: fraction of the condensates which is retained, i.e. which does not precipitate.
!       if zretained=1. ==> reversible moist ascent.
!                      it is assumed that all the parcel's condensed
!                      water is retained, thus liquid and ice sustents reduce the buoyancy.
!        if zretained=0. ==> "irreversible" (pseudo-adiabatic) moist ascent.
!                       liquid and ice sustents precipitate
!                       instantaneously and thus do not affect the buoyancy.
!       zretained can be used with values between 0. and 1..
!-------------------------------------------------
!
zretained=0._JPRB
!
!-------------------------------------------------
! Initialize to zero.
!-------------------------------------------------
!
pcin=0._JPRB
pcape=0._JPRB
klc=0
klfc=0
klnb=0
kcloud=0
pthetae_top=0._JPRB
pprec=0._JPRB
!
!-------------------------------------------------
! Loop over origin of ascents.
! This loop can be done indifferently upwards or downwards.
!-------------------------------------------------
!
do jlev1=klev,1,-1
    !
    !-------------------------------------------------
    ! ipos:
    !   0 if parcel between LO and LC.
    !   1 if parcel between LC and LFC.
    !   2 if parcel between LFC and LNB.
    !   3 if parcel between LNB and top of profile.
    !-------------------------------------------------
    !
    ipos=0
    !
    !-------------------------------------------------
    ! For each LO, one will raise the parcel up to the top.
    !-------------------------------------------------
    !
    zt=pt(jlev1)
    zqv=pqv(jlev1)
    if(zqv/qs(zt,pp(jlev1)) > 0.9) then
        !
        !-------------------------------------------------
        ! "Near saturation" cloud.
        !-------------------------------------------------
        !
        if(kcloud(jlev1) == 0) kcloud(jlev1)=2
    endif
    zprec=0._JPRB
    zql=0._JPRB
    zqi=0._JPRB
    do jlev=jlev1,2,-1
        !
        !-------------------------------------------------
        ! Saturation specific humidity.
        !-------------------------------------------------
        !
        zqs=qs(zt,pp(jlev))
        !
        !-------------------------------------------------
        ! Pressure and saturation.
        !-------------------------------------------------
        !
        zpress=pp(jlev)
        llsat=zqv > 0.99*zqs ! true if saturated parcel.
        !
        !-------------------------------------------------
        ! The parcel buoyancy is computed from the ratio
        ! between density of the parcel (which is a mixture of dry air, water vapour zqv
        ! and condensates zqc) and density of the environmental air.
        ! Note that zqc is zql+zqi and thus will be 0. if zretained=0.,
        ! i.e. if liquid and ice sustents are supposed to precipitate instantaneously.
        !-------------------------------------------------
        !
        zqc=zql+zqi
        zbuoy=(trho(zt,zqv,zqc)/tv(pt(jlev),pqv(jlev))-1._JPRB)*r_hum(pqv(jlev))*pt(jlev)
        llbuoy=zbuoy >= 0._JPRB ! true if buoyant parcel.
        !
        !-------------------------------------------------
        ! CIN and CAPE integrals.
        !-------------------------------------------------
        !
        if(jlev < jlev1) then
            zdlog=log(pp(jlev+1)/pp(jlev))
            zrt=0.5_JPRB*(zbuoy+zbuoy_prec)*zdlog
            !zrt=0.5_JPRB*(zbuoy+zbuoy_prec)*(pp(jlev+1)-pp(jlev))/(0.5_JPRB*(pp(jlev)+pp(jlev+1)))
            if(zrt > 0._JPRB) then
                !
                !-------------------------------------------------
                ! Cumulate CAPE if positive contribution.
                !-------------------------------------------------
                !
                pcape(jlev1)=pcape(jlev1)+zrt
            else
                !
                !-------------------------------------------------
                ! Cumulate CIN if negative contribution and below LFC.
                !-------------------------------------------------
                !
                if(ipos <= 1) pcin(jlev1)=pcin(jlev1)+zrt
            endif
        endif
        zbuoy_prec=zbuoy
        if(lldebug .and. jlev1 == klev) then
            !
            !-------------------------------------------------
            ! Saturation and CAPE profiles.
            !-------------------------------------------------
            !
            write(77,fmt='(3i3,5(a,g9.3),a,i3,2(a,l3),2(a,g9.3))') &
            & jlev1,jlev,klev-jlev+1,' zqv=',zqv,' zqs=',zqs,' zt=',zt-rtt &
            & ,' pt=',pt(jlev)-rtt,' pp=',pp(jlev)/100.,' ipos=',ipos,' sat=',llsat,' buoy=',llbuoy &
            &,' pcin=',pcin(jlev1),' pcape=',pcape(jlev1)
            !
            !-------------------------------------------------
            ! Theta, thetaV and thetaVL profiles.
            !-------------------------------------------------
            !
            write(78,fmt='(1(a,i2.2),5(a,g10.4),2(a,l3),9(a,g10.4))') &
            & 'niv=',jlev,' theta = ',theta(pp(jlev),zt),' thetaV = ',thetav(pp(jlev),zt,zqv) &
            & ,' thetaVL = ',thetavl(pp(jlev),zt,zqv,zqc)
            !
            !-------------------------------------------------
            ! Theta, thetaV and thetaVL profiles.
            !-------------------------------------------------
            !
            write(79,fmt='(9g16.7)') theta(pp(jlev),zt),-real(jlev)
            write(80,fmt='(9g16.7)') thetav(pp(jlev),zt,zqv),-real(jlev)
            write(81,fmt='(9g16.7)') thetal_KE(pp(jlev),zt,zqv,zqc),-real(jlev)
            write(82,fmt='(9g16.7)') thetavl(pp(jlev),zt,zqv,zqc),-real(jlev)
            !
            !-------------------------------------------------
            ! qv and qc=ql+qi profiles.
            !-------------------------------------------------
            !
            write(83,fmt='(9g16.7)') zqv,-real(jlev)
            write(84,fmt='(9g16.7)') zqc,-real(jlev)
        endif
        !
        !-------------------------------------------------
        ! Check-up transitions between LC, LFC and LNB.
        !-------------------------------------------------
        !
        if(llsat) then
            !
            !-------------------------------------------------
            ! Saturated parcel.
            !-------------------------------------------------
            !
            if(llbuoy) then
                !
                !-------------------------------------------------
                ! Buoyant parcel.
                !-------------------------------------------------
                !
                if(ipos == 0) then
                    !
                    !-------------------------------------------------
                    ! While raising to LC, one has found both LC and LFC!...
                    !-------------------------------------------------
                    !
                    ipos=2
                    klc(jlev1)=jlev
                    klfc(jlev1)=jlev
                elseif(ipos == 1) then
                    !
                    !-------------------------------------------------
                    ! While raising to LFC, one has found LFC.
                    !-------------------------------------------------
                    !
                    ipos=2
                    klfc(jlev1)=jlev
                elseif(ipos == 2) then
                    !
                    !-------------------------------------------------
                    ! While raising to LNB, one has to go on raising.
                    !-------------------------------------------------
                    !
                else
                    print*,'cin_cape/ERROR: unexpected ipos!...'
                    stop 'call abort'
                endif
            else
                !
                !-------------------------------------------------
                ! Unbuoyant parcel.
                !-------------------------------------------------
                !
                if(ipos == 0) then
                    !
                    !-------------------------------------------------
                    ! While raising to LC, one has found LC.
                    !-------------------------------------------------
                    !
                    ipos=1
                    klc(jlev1)=jlev
                elseif(ipos == 1) then
                    !
                    !-------------------------------------------------
                    ! While raising to LFC, one has to go on raising.
                    !-------------------------------------------------
                    !
                elseif(ipos == 2) then
                    !
                    !-------------------------------------------------
                    ! While raising to LNB, one has found LNB.
                    ! Raising from jlev1 can be stopped here.
                    !-------------------------------------------------
                    !
                    ipos=3
                    klnb(jlev1)=jlev
                    exit
                else
                    print*,'cin_cape/ERROR: unexpected ipos!...'
                    stop 'call abort'
                endif
            endif
        else
            !
            !-------------------------------------------------
            ! Unsaturated parcel.
            !-------------------------------------------------
            !
            if(llbuoy) then
                !
                !-------------------------------------------------
                ! Buoyant parcel.
                !-------------------------------------------------
                !
                if(ipos == 0) then
                    !
                    !-------------------------------------------------
                    ! While raising to LC, one has to go on raising.
                    !-------------------------------------------------
                    !
                elseif(ipos == 1) then
                    !
                    !-------------------------------------------------
                    ! The parcel is unsaturated and buoyant, above LC.
                    ! Thus another LC point exists above.
                    ! One restarts the search for LC.
                    !-------------------------------------------------
                    !
                    ipos=0
                elseif(ipos == 2) then
                    !
                    !-------------------------------------------------
                    ! Go on raising to LNB (ipos=2).
                    !-------------------------------------------------
                    !
                else
                    print*,'cin_cape/ERROR: unexpected ipos!...'
                    stop 'call abort'
                endif
            else
                !
                !-------------------------------------------------
                ! Unbuoyant parcel.
                !-------------------------------------------------
                !
                if(ipos == 0) then
                    !
                    !-------------------------------------------------
                    ! Go on raising to LC (ipos=0).
                    !-------------------------------------------------
                    !
                elseif(ipos == 1) then
                    !
                    !-------------------------------------------------
                    ! Go on raising to LFC (ipos=1).
                    !-------------------------------------------------
                    !
                elseif(ipos == 2) then
                    !
                    !-------------------------------------------------
                    ! While raising to LNB, one has found LNB.
                    ! Raising from jlev1 can be stopped here.
                    !-------------------------------------------------
                    !
                    ipos=3
                    klnb(jlev1)=jlev
                    exit
                else
                    print*,'cin_cape/ERROR: unexpected ipos!...'
                    stop 'call abort'
                endif
            endif
        endif
        if(llsat) then
            !
            !-------------------------------------------------
            ! If the parcel is supersaturated, supersaturation is removed.
            ! This is done trough an isobaric transformation from (zt,zqv) to (zt1,zqv1).
            !-------------------------------------------------
            !
            call evol_ad_hum_isobare(zt,zqv,pp(jlev),zt1,zqv1)
            zadd=zretained*(zqv-zqv1)
            if(zt1 >= rtt) then
                zql=zql+zadd
            else
                zqi=zqi+zadd
            endif
            !
            !-------------------------------------------------
            ! Moist adiabatic ascent.
            ! Transformation from (zt1,zqv1) to (zt2,zqv2).
            !-------------------------------------------------
            !
            zt2=t_evol_ad_hum(zt1,pp(jlev),pp(jlev-1))
            zqv2=qs(zt2,pp(jlev-1))
            if(zqv1 > zqv2) then
                zadd=zretained*(zqv1-zqv2)
                if(zt2 >= rtt) then
                    zql=zql+zadd
                else
                    zqi=zqi+zadd
                endif
            endif
            !
            !-------------------------------------------------
            ! Cumulate precipitations from ascent started at jlev1.
            !-------------------------------------------------
            !
            zprec=zprec+(zqv-zqv2)*(pp(jlev)-pp(jlev-1))/rg
            if(zqv < zqv2) then
                print*,'cin_cape/ERROR: negative precipitations!... ' &
                & ,zprec,zqv,zqv2,pp(jlev),pp(jlev-1)
                stop 'call abort'
            endif
            !
            !-------------------------------------------------
            ! Update parcel state.
            !-------------------------------------------------
            !
            zt=zt2
            zqv=zqv2
        else
            !
            !-------------------------------------------------
            ! Dry adiabatic ascent.
            !-------------------------------------------------
            !
            zt=t_evol_ad_seche(zt,zqv,pp(jlev),pp(jlev-1))
        endif
    enddo
    if(lldebug .and. jlev1 == klev) print*,'Final ql=',zql,', final qi=',zqi
    !
    !-------------------------------------------------
    ! If CAPE is 0, CIN is put also to 0, in order
    ! not to saturate the graphics with very negatice CINs
    ! where anyway no convection is to be expected.
    !-------------------------------------------------
    !
    !if(pcape(jlev1) == 0._JPRB) pcin(jlev1) = 0._JPRB
    !
    !-------------------------------------------------
    ! If some CAPE exists, al levels from LC to LNB are cloudy ones.
    !-------------------------------------------------
    !
    if(pcape(jlev1) /= 0._JPRB) then
        if(klc(jlev1) == 0 .or. klnb(jlev1) == 0) then
            !
            !-------------------------------------------------
            ! Buoyancy in dry air. No cloud.
            !-------------------------------------------------
            !
        else
            !
            !-------------------------------------------------
            ! Usual case, for which buoyancy appeared
            ! at LFC, i.e. AFTER saturation.
            !-------------------------------------------------
            !
            if(lldebug) print*,'Parcel raised from level ',jlev1,': LNB at ',klnb(jlev1),', LC at ',klc(jlev1)
            do jlev=klnb(jlev1),klc(jlev1)
                kcloud(jlev)=1
            enddo
            pprec=pprec+zprec
        endif
    endif
    !
    !-------------------------------------------------
    ! Compute potential temperature at LNB.
    !-------------------------------------------------
    !
    if(ipos == 3) then
        pthetae_top(jlev1)=theta(zpress,zt)
    else
        pthetae_top(jlev1)=theta(pp(jlev1),pt(jlev1))
    endif
enddo
end
function hcla(klev,ptheta,pz,cdmethode)
! --------------------------------------------------------------
! **** *hcla* Hauteur de la couche limite atmosphérique.
! --------------------------------------------------------------
! Subject:
! Explicit arguments:
! Implicit arguments:
! Method:
! Externals:
! Auteur/author:   2002-03, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! Input:
!   klev: nombre de niveaux du profil de theta.
!   ptheta: profil vertical de theta (K).
!      Remarque: s'il est disponible, il est préférable de fournir en entrée
!      theta_vl plutôt que theta: le diagnostic de PBL sera plus précis.
!   pz: profil vertical de l'élévation (m).
!      ATTENTION: pz doit croître de klev à 1.
!      pz doit être une élévation au dessus de la surface,
!      i.e. ne doit pas être une altitude. pz(klev) peut être
!      nul ou non, i.e. les tableaux d'entrée
!      peuvent contenir ou non la surface.
!   cdmethode: méthode de calcul de la hauteur de CLA:
!      plusieurs méthodes ont en effet été codées dans la présente fonction.
!      Voir les commentaires plus bas pour détail des méthodes.
! Output:
!   hcla: hauteur de la couche limite atmosphérique (m).
! --------------------------------------------------------------
!
!-------------------------------------------------
! Types implicites.
!-------------------------------------------------
!
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
character*(*) cdmethode
INTEGER(KIND=JPIM) klev,jlev
REAL(KIND=JPRB) ptheta(klev), pz(klev)
REAL(KIND=JPRB) ztheta(klev+1), zz(klev+1)
REAL(KIND=JPRB) hcla,zkhi0,zkhi1,zint,zmoy,zx,zpsi
INTEGER(KIND=JPIM) ilev
!
!-------------------------------------------------
! Si les tableaux d'entrée ne contiennent pas la surface, on l'y ajoute.
!-------------------------------------------------
!
if(pz(klev) /= 0._JPRB) then
    !
    !-------------------------------------------------
    ! Il faut ajouter la surface.
    !-------------------------------------------------
    !
    ilev=klev+1
    do jlev=1,klev
        zz(jlev)=pz(jlev)
        ztheta(jlev)=ptheta(jlev)
    enddo
    zz(klev+1)=0._JPRB
    ztheta(klev+1)=ptheta(klev)
else
    !
    !-------------------------------------------------
    ! La surface est déjà présente. Rien à ajouter.
    !-------------------------------------------------
    !
    ilev=klev
    zz=pz
    ztheta=ptheta
endif
!
!-------------------------------------------------
! Test sur les méthodes.
!-------------------------------------------------
!
if(cdmethode(1:len_trim(cdmethode)) == 'DINT') then
    !
    !-------------------------------------------------
    ! Méthode par double intégrale.
    ! Auteur: J.M. Piriou 2002.
    ! Avantages:
    !   - robustesse numérique
    ! Défauts:
    !-------------------------------------------------
    !
    zkhi0=0.25
    zkhi1=0.12
    !
    !-------------------------------------------------
    ! Intégrale ascendante.
    !-------------------------------------------------
    !
    hcla=0._JPRB
    zint=0._JPRB
    do jlev=ilev-1,1,-1
        !
        !-------------------------------------------------
        ! Intégrale de theta.
        !-------------------------------------------------
        !
        zint=zint+(zz(jlev)-zz(jlev+1))*0.5_JPRB*(ztheta(jlev)+ztheta(jlev+1))
        !
        !-------------------------------------------------
        ! Ecart entre theta du niveau courant
        ! et la moyenne de theta entre la surface et le niveau courant.
        !-------------------------------------------------
        !
        zmoy=1._JPRB/zz(jlev)*zint
        zx=ztheta(jlev)-zmoy
        !
        !-------------------------------------------------
        ! Fonction poids psi.
        !-------------------------------------------------
        !
        !zpsi=1._JPRB/(1._JPRB+exp(max(-10.,min(10.,(zx-zkhi0)/(zkhi1/6.)))))
        zpsi=max(0._JPRB,min(1._JPRB,(zkhi0-zx)/zkhi1+0.5_JPRB))
        !
        !-------------------------------------------------
        ! Intégrale de dz, avec pour poids psi.
        !-------------------------------------------------
        !
        hcla=hcla+(zz(jlev)-zz(jlev+1))*zpsi
    enddo
elseif(cdmethode(1:len_trim(cdmethode)) == 'AY1996') then
    !
    !-------------------------------------------------
    ! Méthode par simple intégrale, ref Ayotte and al., 1996, in BLM.
    ! Avantages:
    !   - simplicité
    !   - robustesse numérique
    ! Défauts:
    !   - sensible aux "Diracs", i.e. aux niveaux où une forte
    !     fluctuation de theta existe, même si le niveau n'est pas d'épaisseur significative;
    !     exemples: présence d'instabilités numériques, forte inversion
    !     entre le niveau le plus bas et la surface,
    !     conduisant alors à une hauteur estimée de CLA nulle.
    !   - l'épaisseur de CLA est discrète, i.e. passe brusquement
    !     de la hauteur d'un niveau à celle du suivant, ce même si
    !     le profil de theta évolue continûment.
    !-------------------------------------------------
    !
    !
    !-------------------------------------------------
    ! Intégrale ascendante.
    !-------------------------------------------------
    !
    zint=0._JPRB
    do jlev=ilev-1,1,-1
        !
        !-------------------------------------------------
        ! Intégrale de theta.
        !-------------------------------------------------
        !
        zint=zint+(zz(jlev)-zz(jlev+1))*0.5_JPRB*(ztheta(jlev)+ztheta(jlev+1))
        !
        !-------------------------------------------------
        ! Ecart entre theta du niveau courant
        ! et la moyenne de theta entre la surface et le niveau courant.
        !-------------------------------------------------
        !
        zmoy=1._JPRB/zz(jlev)*zint
        zx=ztheta(jlev)-zmoy
        !
        !-------------------------------------------------
        ! .
        !-------------------------------------------------
        !
        if(zx > 0.25) then
            hcla=zz(jlev+1)
            return
        endif
    enddo
else
    write(*,fmt=*) 'hcla/ERREUR: méthode de calcul de la CLA non attendue!...'
    write(*,fmt=*) cdmethode(1:len_trim(cdmethode))
    stop 'call abort'
endif
end
function cp(pqv,pql,pqi)
! --------------------------------------------------------------
! **** *cp* Chaleur massique de l'air humide.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
! pqv  humidité spécifique vapeur (sans dimension).
! pql  humidité spécifique liquide (sans dimension).
! pqi  humidité spécifique glace (sans dimension).
! En sortie: chaleur massique de l'air humide (J/kg/K).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RCW
USE const_ther, ONLY : RCS
implicit none
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PQL
REAL(KIND=JPRB) :: pqi
REAL(KIND=JPRB) cp
cp=rcpd*(1._JPRB-pqv-pql-pqi)+rcpv*pqv+rcw*pql+rcs*pqi
end
function e(pq,pp)
! --------------------------------------------------------------
! **** *e* Tension de vapeur en fonction de l'humidité spécifique et de la pression.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: pq humidité spécifique (sans dimension).
! pp pression en Pa.
! En sortie: e en Pa.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RD
USE const_ther, ONLY : RV

implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQ
REAL(KIND=JPRB) e
e=pp*pq/((1._JPRB-pq)*rd/rv+pq)
end
function es(pt)
! --------------------------------------------------------------
! **** *es* Fonction es(T) par rapport à l'eau ou la glace.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.F. Geleyn.
! Modifications:
! --------------------------------------------------------------
! En entree: température en K.
! En sortie: es en Pa.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RALPD
USE const_ther, ONLY : RALPW
USE const_ther, ONLY : RBETD
USE const_ther, ONLY : RBETW
USE const_ther, ONLY : RGAMD
USE const_ther, ONLY : RGAMW
USE const_ther, ONLY : RTT
implicit none
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) es
es=exp( &
& (ralpw+ralpd*max(0._JPRB,sign(1._JPRB,rtt-pt))) &
& -(rbetw+rbetd*max(0._JPRB,sign(1._JPRB,rtt-pt)))/pt &
& -(rgamw+rgamd*max(0._JPRB,sign(1._JPRB,rtt-pt)))*log(pt))
end
function ess(pt)
! --------------------------------------------------------------
! **** *ess* Fonction es(T) par rapport à la glace.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.F. Geleyn.
! Modifications:
! --------------------------------------------------------------
! En entree: température en K.
! En sortie: es en Pa.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RALPS
USE const_ther, ONLY : RBETS
USE const_ther, ONLY : RGAMS
implicit none
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) ess
ess=exp(ralps-rbets/pt-rgams*log(pt))
end
function esw(pt)
! --------------------------------------------------------------
! **** *esw* Fonction es(T) par rapport à l'eau.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.F. Geleyn.
! Modifications:
! --------------------------------------------------------------
! En entree: température en K.
! En sortie: es en Pa.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RALPW
USE const_ther, ONLY : RBETW
USE const_ther, ONLY : RGAMW
implicit none
REAL(KIND=JPRB) :: PT,esw
esw=exp(ralpw-rbetw/pt-rgamw*log(pt))
end
subroutine evol_ad_hum_isobare(pt0,pqv0,pp0,pt,pqv)
! --------------------------------------------------------------
! **** *evol_ad_hum_isobare* Calcul de l'état final d'une condensation isobare.
! --------------------------------------------------------------
! Sujet:
! On passe d'un état (T0,qv0,p0) avec qv0 > qs(T0,p0)
! à un état (T,qv,p0), en vérifiant cp*dt+L*dq=0, et qv=qs(T,p0), et à pression constante.
! Arguments explicites:
! Arguments implicites:
! Methode:
!   On résout en T
!      f(T)=cp*(T-T0)+L*(q-q0)=0
!   avec la contrainte q=qs(T,p0),
!   On résout par la méthode de Newton, en itérant
!   T --> T-f(T)/f'(T), avec pour point de départ T0.
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt0: température de départ (K).
!   pqv0: humidité spécifique de départ (kg/kg).
!   pp0: pression de départ et d'arrivée (Pa).
! En sortie:
!   pt: température d'arrivée (K).
!   pqv: humidité spécifique d'arrivée (kg/kg).
!       Elle est égale à qs(pt,pp0).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RTT
implicit none
INTEGER(KIND=JPIM) :: JIT
REAL(KIND=JPRB) :: PP0
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PQV0
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: PT0
REAL(KIND=JPRB) :: ZCP
REAL(KIND=JPRB) :: ZDELARG
REAL(KIND=JPRB) :: ZL
REAL(KIND=JPRB) :: ZQI
REAL(KIND=JPRB) :: ZQL
REAL(KIND=JPRB) :: ZT_DEPART,qs,folh,cp,fderqs,fderfolh

pt=pt0
pqv=qs(pt,pp0)
zql=0._JPRB
zqi=0._JPRB
do jit=1,10
    zt_depart=pt
    !
    !-------------------------------------------------
    ! Chaleur latente.
    !-------------------------------------------------
    !
    zdelarg=max(0._JPRB,sign(1._JPRB,rtt-pt))
    zl=folh(pt,zdelarg)
    !
    !-------------------------------------------------
    ! Itération de Newton.
    !-------------------------------------------------
    !
    zcp=cp(pqv,zql,zqi)
    pt=pt-(zcp*(pt-pt0)+zl*(pqv-pqv0)) &
    & /(zcp+(rcpv-rcpd+zl)*fderqs(pt,pp0)+pqv*fderfolh(zdelarg))
    !
    !-------------------------------------------------
    ! Vapeur saturante.
    !-------------------------------------------------
    !
    pqv=qs(pt,pp0)
    !
    !-------------------------------------------------
    ! On sort de la boucle de Newton
    ! si on a la solution à epsilon près.
    !-------------------------------------------------
    !
    if(abs(pt-zt_depart) < 0.01) exit
    zt_depart=pt
enddo
end
function fderqs(pt,pp)
! --------------------------------------------------------------
! **** *fderqs* Fonction dérivée partielle par rapport à la température de l'humidité spécifique saturante.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:  2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: pt température en K.
! pp pression en Pa.
! En sortie: humidité spécifique saturante (sans dimension).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RD
USE const_ther, ONLY : RETV
USE const_ther, ONLY : RV
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: ZES
REAL(KIND=JPRB) :: ZRAPP,fderqs,es,fodles

zes=es(pt)
zrapp=rv/rd*pp/zes
fderqs=zrapp/(zrapp-retv)**2*fodles(pt)
end
function fodles(pt)
! --------------------------------------------------------------
! **** *fodles* Fonction d(ln(es(T)))/dT.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.F. Geleyn.
! Modifications:
! --------------------------------------------------------------
! En entree: température en K.
! En sortie: es en Pa.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RBETD
USE const_ther, ONLY : RBETW
USE const_ther, ONLY : RGAMD
USE const_ther, ONLY : RGAMW
USE const_ther, ONLY : RTT
implicit none
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: ZDELARG,fodles

!
! FONCTION DERIVEE DU LOGARITHME NEPERIEN DE LA PRECEDENTE (FOEW) .
! INPUT : pt = TEMPERATURE
! PDELARG = 0 SI EAU (QUELQUE SOIT pt)
! 1 SI GLACE (QUELQUE SOIT pt).
zdelarg=max(0._JPRB,sign(1._JPRB,rtt-pt))
fodles = ( &
& ( rbetw+zdelarg*rbetd ) &
& - ( rgamw+zdelarg*rgamd ) * pt ) &
& / ( pt*pt )
end
function folh(pt,pdelarg)
! --------------------------------------------------------------
! **** *folh* Fonction chaleur latente vapeur/eau ou vapeur/glace.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-09, J.F. Geleyn.
! Modifications:
! --------------------------------------------------------------
! FONCTION CHALEUR LATENTE .
! Entrée: pt = TEMPERATURE
! PDELARG = 0 SI EAU (QUELQUE SOIT pt)
! 1 SI GLACE (QUELQUE SOIT pt).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RBETD
USE const_ther, ONLY : RBETW
USE const_ther, ONLY : RGAMD
USE const_ther, ONLY : RGAMW
USE const_ther, ONLY : RV
USE const_ther, ONLY : RTT
implicit none
REAL(KIND=JPRB) :: PDELARG
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) folh

folh=rv*((rbetw+pdelarg*rbetd)-(rgamw+pdelarg*rgamd)*pt) ! L complet (eau liquide/glace).
!folh=(2.501-0.00237*(pt-rtt))*1.e6 ! L Bolton (i.e. L vapeur/eau liquide).
!folh=2.5e6 ! L constant.

end
function fderfolh(pdelarg)
! --------------------------------------------------------------
! **** *fderfolh* Fonction dérivée partielle par rapport à la température de la fonction chaleur latente vapeur/eau ou vapeur/glace.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:  2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! FONCTION CHALEUR LATENTE .
! Entrée:
! PDELARG = 0 SI EAU (QUELQUE SOIT pt)
! 1 SI GLACE (QUELQUE SOIT pt).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RGAMD
USE const_ther, ONLY : RGAMW
USE const_ther, ONLY : RV
implicit none
REAL(KIND=JPRB) :: PDELARG
REAL(KIND=JPRB) fderfolh

fderfolh=-rv*(rgamw+pdelarg*rgamd) ! L complet (eau liquide/glace).
!fderfolh=-0.00237e6 ! L Bolton (i.e. L vapeur/eau liquide).
!fderfolh=0._JPRB ! L constant.

end
function hr(pp,pt,pqv)
! --------------------------------------------------------------
! **** *hr* Fonction humidité relative.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   hr (sans dimension).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PT,hr,e,es

hr=e(max(0._JPRB,pqv),pp)/es(pt)
end
subroutine point_condens(pt0,pqv0,pp0,ptcond,ppcond)
! --------------------------------------------------------------
! **** *point_condens* Calcul du point de condensation d'une particule donnée par (T0, qv0, p0).
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
!   On résout en p
!      qs(T,p)=qv0
!      avec T=T0*(p0/p)**(R/cp)
! On résout par la méthode de Newton, en itérant
!   p --> p-f(p)/f'(p), avec pour point de départ p0.
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt0: température de départ (K).
!   pqv0: humidité spécifique de départ (Pa).
!   pp0: pression de départ (Pa).
! En sortie:
!   ptcond température du point de condensation (K).
!   ppcond pression du point de condensation (Pa).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
INTEGER(KIND=JPIM) :: JIT
REAL(KIND=JPRB) :: PP0
REAL(KIND=JPRB) :: PPCOND
REAL(KIND=JPRB) :: PQV0
REAL(KIND=JPRB) :: PT0
REAL(KIND=JPRB) :: PTCOND
REAL(KIND=JPRB) :: ZDERI
REAL(KIND=JPRB) :: ZDP
REAL(KIND=JPRB) :: ZFONC
REAL(KIND=JPRB) :: ZPPREC
REAL(KIND=JPRB) :: ZQV
REAL(KIND=JPRB) :: ZTPLUS,qs,t_evol_ad_seche

ptcond=pt0
ppcond=pp0
zdp=5.
zqv=0._JPRB
do jit=1,10
    zpprec=ppcond
    zfonc=qs(ptcond,ppcond) ! valeur en p.
    ztplus=t_evol_ad_seche(ptcond,zqv,ppcond,ppcond+zdp) ! T(p+dp).
    zderi=(qs(ztplus,ppcond+zdp)-zfonc)/zdp ! dérivée [qs(T(p+dp),p+dp)-qs(T,p)]/dp.
    ppcond=ppcond-(zfonc-pqv0)/zderi
    ptcond=t_evol_ad_seche(ptcond,zqv,zpprec,ppcond)
    if(abs(ppcond-zpprec) < 50.) exit
enddo
end
function qs(pt,pp)
! --------------------------------------------------------------
! **** *qs* humidité spécifique saturante en fonction de T et p.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: pt température en K.
! pp pression en Pa.
! En sortie: humidité spécifique saturante (sans dimension).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: ZES,qs,es,qv

zes=es(pt)
qs=qv(zes,pp)
end
function qv(pe,pp)
! --------------------------------------------------------------
! **** *qv* qv en fonction de la tension de vapeur et de la pression.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: pe tension de vapeur en Pa.
! pp pression en Pa.
! En sortie: q (sans dimension).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RD
USE const_ther, ONLY : RV
implicit none
REAL(KIND=JPRB) :: PE
REAL(KIND=JPRB) :: PP,qv

qv=pe/(rv/rd*(pp-pe)+pe)
end
function r_hum(pqv)
! --------------------------------------------------------------
! **** *r_hum* Constante spécifique de l'air humide.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
! pqv  humidité spécifique vapeur (sans dimension).
! En sortie: constante spécifique de l'air humide (J/kg/K).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RD
USE const_ther, ONLY : RV
implicit none
REAL(KIND=JPRB) :: PQV,r_hum

r_hum=rd+(rv-rd)*pqv
end
function t_evol_ad_hum(pt0,pp0,pp)
! --------------------------------------------------------------
! **** *t_evol_ad_hum* Calcul de l'état final d'une évolution pseudo-adiabatique humide.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
!   On résout en T
!      f(T)=cp*(T-T0)+L*(q-q0)+phi-phi0=0
!   soit f(T)=cp*(T-T0)+L*(q-q0)-R*T*log(p/p0)=0
!   avec la contrainte q=qs(T,p),
!   et sachant que q0=qs(T0,p0).
!   On résout par la méthode de Newton, en itérant
!   T --> T-f(T)/f'(T), avec pour point de départ T0.
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt0: température de départ (K).
!   pp0: pression de départ (Pa).
!   pp: pression d'arrivée (Pa).
! En sortie:
!   température d'arrivée (K).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RD
USE const_ther, ONLY : RTT
USE const_ther, ONLY : RV
implicit none
INTEGER(KIND=JPIM) :: IETAPES
INTEGER(KIND=JPIM) :: JETAPES
INTEGER(KIND=JPIM) :: JIT
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PP0
REAL(KIND=JPRB) :: PT0
REAL(KIND=JPRB) :: ZCP
REAL(KIND=JPRB) :: ZDELARG
REAL(KIND=JPRB) :: ZDERL
REAL(KIND=JPRB) :: ZETAPE
REAL(KIND=JPRB) :: ZL
REAL(KIND=JPRB) :: ZLOG
REAL(KIND=JPRB) :: ZP_ARRIVEE
REAL(KIND=JPRB) :: ZP_DEPART
REAL(KIND=JPRB) :: ZQI
REAL(KIND=JPRB) :: ZQL
REAL(KIND=JPRB) :: ZQV
REAL(KIND=JPRB) :: ZQV_DEPART
REAL(KIND=JPRB) :: ZRDLOG
REAL(KIND=JPRB) :: ZT
REAL(KIND=JPRB) :: ZT_DEPART,t_evol_ad_hum,qs,folh,fderfolh,r_hum,cp,fderqs
REAL(KIND=JPRB) :: zt_prec

!
!-------------------------------------------------
! L'écart de pression à effectuer doit être
! cassé en suffisamment d'étapes pour que le calcul
! discret soit suffisamment précis.
!-------------------------------------------------
!
zetape=5000. ! pas de pression conseillé (Pa).
ietapes=nint(abs(pp-pp0)/zetape)+1
zt=pt0
do jetapes=1,ietapes
    zp_depart=pp0+(pp-pp0)*real(jetapes-1)/real(ietapes)
    zp_arrivee=pp0+(pp-pp0)*real(jetapes)/real(ietapes)
    zt_depart=zt
    zqv_depart=qs(zt_depart,zp_depart)
    zql=0._JPRB
    zqi=0._JPRB
    zlog=log(zp_arrivee/zp_depart)
    do jit=1,10
        !
        !-------------------------------------------------
        ! Vapeur saturante.
        !-------------------------------------------------
        !
        zqv=qs(zt,zp_arrivee)
        !
        !-------------------------------------------------
        ! Chaleur latente.
        !-------------------------------------------------
        !
        zdelarg=max(0._JPRB,sign(1._JPRB,rtt-zt_depart))
        !
        ! Calcul où l'on considère que toute la chaleur latente libérée
        ! est récupérée par la vapeur d'eau pour se réchauffer.
        !
        zl=folh(zt,zdelarg) ; zderl=fderfolh(zdelarg)
        !
        ! Calcul où l'on considère qu'une part seulement de la chaleur latente libérée
        ! est récupérée par la vapeur d'eau pour se réchauffer:
        ! le reste reste dans l'eau liquide ou glace.
        ! Ce calcul fournit des CAPE plus réalistes,
        ! mais n'est pas conservatif d'une énergie totale
        ! qui ne prendrait pas en compte l'énergie interne des particules
        ! d'eau et de glace.
        !
        !zratio=0.92 ; zl=zratio*folh(zt,zdelarg) ; zderl=zratio*fderfolh(zdelarg)
        !
        !-------------------------------------------------
        ! Itération de Newton.
        !-------------------------------------------------
        !
        zrdlog=r_hum(zqv)*zlog
        zcp=cp(zqv,zql,zqi)
        zt_prec=zt
        zt=zt-(zcp*(zt-zt_depart)+zl*(zqv-zqv_depart)-zt*zrdlog) &
        & /(zcp+(rcpv-rcpd+zl-zlog*zt*(rv-rd))*fderqs(zt,zp_arrivee)+zqv*zderl-zrdlog)
        !
        !-------------------------------------------------
        ! On sort de la boucle de Newton
        ! si on a la solution à epsilon près.
        !-------------------------------------------------
        !
        if(abs(zt-zt_prec) < 0.01) exit
    enddo
enddo
t_evol_ad_hum=zt
end
function t_evol_ad_seche(pt0,pqv0,pp0,pp)
! --------------------------------------------------------------
! **** *t_evol_ad_seche* Calcul de l'état final d'une évolution adiabatique sèche.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt0: température de départ (K).
!   pqv0: humidité spécifique de départ (et d'arrivée, puisqu'aucune condensation ici) (kg/kg).
!         l'humidité spécifique sert simplement à calculer R et cp.
!   pp0: pression de départ (Pa).
!   pp: pression d'arrivée (Pa).
! En sortie:
!   t_evol_ad_seche: température d'arrivée (K).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PP0
REAL(KIND=JPRB) :: PQV0
REAL(KIND=JPRB) :: PT0
REAL(KIND=JPRB) :: ZQI
REAL(KIND=JPRB) :: ZQL,t_evol_ad_seche,r_hum,cp

zql=0._JPRB
zqi=0._JPRB
t_evol_ad_seche=pt0*(pp/pp0)**(r_hum(pqv0)/cp(pqv0,zql,zqi))
end
function td(pe)
! --------------------------------------------------------------
! **** *td* Calcul de Td en fonction de la tension de vapeur.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   96-04, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: pe tension de vapeur en Pa.
! En sortie: Td en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
INTEGER(KIND=JPIM) :: JIT
REAL(KIND=JPRB) :: PE
REAL(KIND=JPRB) :: ZDERI
REAL(KIND=JPRB) :: ZDT
REAL(KIND=JPRB) :: ZES
REAL(KIND=JPRB) :: ZT
REAL(KIND=JPRB) :: ZTPREC,es,td

zt=280.
!
! On itère une boucle de Newton
! pour annuler la fonction es(t)-e.
!
zdt=0.1
do jit=1,10
    zes=es(zt)
    zderi=(es(zt+zdt)-zes)/zdt
    ztprec=zt
    zt=zt-(zes-pe)/zderi
    if(abs(zt-ztprec) < 0.01) exit
enddo
td=zt
end
function theta(pp,pt)
! --------------------------------------------------------------
! **** *theta* Fonction température potentielle.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   98-01, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt température en K.
!   pp pression en Pa.
! En sortie:
!   theta en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RD
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) theta

theta=pt*(ratm/pp)**(rd/rcpd)
end
function t(pp,ptheta)
! --------------------------------------------------------------
! **** *t* Compute temperature from pressure and potential temperature.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2001-01, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   ptheta potential temperature in K.
!   pp pressure in Pa.
! En sortie:
!   t in K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RD
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PTHETA
REAL(KIND=JPRB) t

t=ptheta*(pp/ratm)**(rd/rcpd)
end
function thetad(pp,pqv)
! --------------------------------------------------------------
! **** *thetad* Fonction température de rosée potentielle.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   thetad en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RD
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQV,thetad,e,td

thetad=td(e(pqv,pp))*(ratm/pp)**(rd/rcpd)
end
function thetae(pp,pt,pqv)
! --------------------------------------------------------------
! **** *thetae* Fonction température potentielle équivalente (calcul discret précis).
! --------------------------------------------------------------
! Sujet:
! Le thetae d'une particule est la température qu'elle aurait
! si on la montait selon une adiabatique sèche jusqu'en son point
! de condensation, puis selon une adiabatique humide jusqu'à
! épuiser son humidité spécifique, puis on la redescendait
! selon une adiabatique sèche jusqu'au niveau de pression standard (ratm dans le code).
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   thetae en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
INTEGER(KIND=JPIM) :: IETAPES
INTEGER(KIND=JPIM) :: JETAPES
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: ZDELTAP
REAL(KIND=JPRB) :: ZP
REAL(KIND=JPRB) :: ZPLIM
REAL(KIND=JPRB) :: ZPPREC
REAL(KIND=JPRB) :: ZQV
REAL(KIND=JPRB) :: ZQV1
REAL(KIND=JPRB) :: ZQVPREC
REAL(KIND=JPRB) :: ZT
REAL(KIND=JPRB) :: ZT1
REAL(KIND=JPRB) :: ZTPREC,thetae,qs,t_evol_ad_hum,t_evol_ad_seche,theta

logical llsat
!
!-------------------------------------------------
! Ascendance jusqu'à épuisement de l'humidité spécifique,
! ce qu'on suppose arriver au niveau p=zplim
!-------------------------------------------------
!
llsat=pqv >= qs(pt,pp)
if(llsat) then
    !
    !-------------------------------------------------
    ! La particule est sursaturée dès le départ.
    ! On élimine cette sursaturation.
    !-------------------------------------------------
    !
    call evol_ad_hum_isobare(pt,pqv,pp,zt,zqv)
else
    zt=pt
    zqv=pqv
endif
zplim=10000. ! pression d'arrêt d'ascendance (Pa).
zdeltap=500. ! pas de pression pour la discrétisation (Pa).
ietapes=nint(abs(pp-zplim)/zdeltap)+1
zpprec=pp
ztprec=zt
zqvprec=zqv
do jetapes=1,ietapes
    zp=pp+(zplim-pp)*real(jetapes)/real(ietapes)
    if(llsat) then
        !
        !-------------------------------------------------
        ! Particule saturée. Ascendance adiabatique humide.
        !-------------------------------------------------
        !
        zt=t_evol_ad_hum(ztprec,zpprec,zp)
        zqv=qs(zt,zp)
    else
        !
        !-------------------------------------------------
        ! Particule insaturée. Ascendance adiabatique sèche.
        !-------------------------------------------------
        !
        zt=t_evol_ad_seche(ztprec,zqvprec,zpprec,zp)
        if(zqvprec > qs(zt,zp)) then
            !
            !-------------------------------------------------
            ! On atteint le point de condensation.
            ! On élimine cette sursaturation.
            !-------------------------------------------------
            !
            call evol_ad_hum_isobare(zt,zqvprec,zp,zt1,zqv1)
            llsat=.true.
            zt=zt1
            zqv=zqv1
        else
            !
            !-------------------------------------------------
            ! On n'atteint pas le point de condensation.
            ! qv est reconduit égal à lui-même.
            !-------------------------------------------------
            !
            zqv=zqvprec
        endif
    endif
    !
    !-------------------------------------------------
    ! Le niveau courant devient le précédent.
    !-------------------------------------------------
    !
    ztprec=zt
    zqvprec=zqv
    zpprec=zp
enddo
!
!-------------------------------------------------
! thetae n'est autre que le theta de la particule
! parvenue au sommet.
!-------------------------------------------------
!
thetae=theta(zpprec,zt)
end
function thetae_bolton(pp,pt,pqv)
! --------------------------------------------------------------
! **** *thetae_bolton* Fonction température potentielle équivalente (calcul direct approché).
! --------------------------------------------------------------
! Sujet:
! Le thetae d'une particule est la température qu'elle aurait
! si on la montait selon une adiabatique sèche jusqu'en son point
! de condensation, puis selon une adiabatique humide jusqu'à
! épuiser son humidité spécifique, puis on la redescendait
! selon une adiabatique sèche jusqu'au niveau de pression standard.
! Arguments explicites:
! Arguments implicites:
! Methode: David Bolton, MWR 1980.
! La formule se veut rapide à calculer, et donc
! fait des hypothèses, telle une dépendance affine de L en T
! sur toute la plage de températures, etc...
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   thetae_bolton en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: ZE
REAL(KIND=JPRB) :: ZR
REAL(KIND=JPRB) :: ZTCOND,thetae_bolton,e

ze=e(max(0._JPRB,pqv),pp)
zr=pqv/(1._JPRB-pqv)*1000. ! r en g/kg.
if(ze /= 0._JPRB) then
    ztcond=2840./(3.5*log(pt)-log(ze/100.)-4.805)+55. ! equ. (21) de Bolton 1980.
    !zhr=ze/es(pt) ; ztcond=1._JPRB/(1._JPRB/(pt-55.)-log(zhr)/2840.)+55. ! equ. (22) de Bolton 1980.
else
    ztcond=pt
endif
thetae_bolton=pt*(ratm/pp)**(0.2854*(1._JPRB-0.28E-3*zr)) &
&*exp((3.376/ztcond-0.00254)*zr*(1+0.81E-3*zr)) ! equ. (43) de Bolton 1980.
end
function thetaes(pp,pt)
! --------------------------------------------------------------
! **** *thetae* Fonction température potentielle équivalente de saturation (calcul discret précis).
! --------------------------------------------------------------
! Sujet:
! Le thetae d'une particule est la température qu'elle aurait
! si elle était saturée au départ (qv=qs(T,p)),
! si on la montait selon une adiabatique sèche jusqu'en son point
! de condensation, puis selon une adiabatique humide jusqu'à
! épuiser son humidité spécifique, puis on la redescendait
! selon une adiabatique sèche jusqu'au niveau de pression standard (ratm dans le code).
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
! En sortie:
!   thetaes en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: thetaes,thetae,qs

thetaes=thetae(pp,pt,qs(pt,pp))
end
function thetaes_bolton(pp,pt)
! --------------------------------------------------------------
! **** *thetaes_bolton* Fonction température potentielle équivalente de saturation (calcul direct approché).
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
! En sortie:
!   thetaes_bolton en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT,thetae_bolton,qs,thetaes_bolton
thetaes_bolton=thetae_bolton(pp,pt,qs(pt,pp))
end
function thetapw(pp,pt,pqv,pql,pqi)
! --------------------------------------------------------------
! **** *thetapw* Fonction theta'w.
! --------------------------------------------------------------
! Sujet:
! CALCUL DE LA TEMPERATURE POTENTIELLE PSEUDO-ADIABATIQUE
! DU THERMOMETRE MOUILLE.
! Arguments explicites:
! Arguments implicites:
!
! Methode.
! --------
!
! CETTE ROUTINE N'A QU'UNE DIMENSION POUR SES VARIABLES D'ENTREE
! AFIN D'ETRE LA PLUS GENERALE POSSIBLE (UTILISATION SUR LES NIVEAUX
! DU MODELE COMME DU POST-PROCESSING, PAR EXEMPLE). TOUT ETAT DE
! L'AIR REALISTE EST ADMIS EN ENTREE ET L'ALGORITHME PREND EN COMPTE
! AUTOMATIQUEMENT UNE POSSIBLE TRANSITION DE PHASE LIQUIDE/GLACE.
! TROIS EQUATIONS IMPLICITES SONT RESOLUES PAR METHODE DE NEWTON:
! - RECHERCHE DU POINT DE SATURATION D'ENTROPIE EGALE PAR
! TRANSFORMATION REVERSIBLE ;
! - RECHERCHE DU POINT DE TEMPERATURE EGALE A CELLE DU POINT
! TRIPLE LE LONG DE L'ADIABATIQUE SATUREE IRREVERSIBLE ;
! - RECHERCHE DU POINT DE PRESSION EGALE A LA REFERENCE
! ATMOSPHERIQUE LE LONG D'UNE AUTRE (PARFOIS LA MEME) ADIABATIQUE
! IRREVERSIBLE.
! REMARQUES :
! - POUR LA PREMIERE ETAPE LA FORME SYMETRIQUE DE L'ENTROPIE
! HUMIDE PROPOSEE PAR P. MARQUET EST UTILISEE AFIN DE PERMETTRE UN
! MELANGE DE PHASES LIQUIDE ET GLACE DANS L'ETAT DE L'AIR ;
! - POUR LES DEUX DERNIERES ETAPES, PLUTOT QUE DE NEGLIGER
! COMME DE COUTUME LE TERME CONTENANT LE CP DU CONDENSAT, L'AUTEUR
! DE LA ROUTINE EN A DERIVE UNE APPROXIMATION QUASI-EXACTE ET PLUTOT
! BON MARCHE ;
! - POUR CES DEUX MEMES ETAPES, LES EBAUCHES DES BOUCLES DE
! NEWTON SONT OBTENUES PAR EXTRAPOLATION D'UNE LINEARISATION LOCALE
! APPROCHEE DES EQUATIONS ADIABATIQUE SATUREES.
!
! THIS ROUTINE HAS ONLY ONE DIMENSIONAL INPUT/OUTPUT ARRAYS IN
! ORDER TO BE THE MOST GENERAL POSSIBLE (USE ON MODEL OR ON POST-
! PROCESSING LEVELS, FOR EXAMPLE). ALL POSSIBLE REALISTIC INPUT
! STATES ARE ALLOWED AND THE ALGORITHM AUTOMATICALLY TAKES INTO
! ACCOUNT THE POTENTIAL LIQUID/ICE WATER TRANSITION.
! THREE IMPLICIT EQUATIONS ARE SOLVED BY NEWTON METHODS :
! - SEARCH OF THE SATURATION POINT OF EQUAL ENTROPY UNDER A
! REVERSIBLE TRANSFORM ;
! - SEARCH OF THE POINT OF TEMPERATURE EQUAL TO THAT OF THE
! TRIPLE POINT ALONG THE IRREVERSIBLE MOIST ADIABAT ;
! - SEARCH OF THE POINT OF REFERENCE ATMOSPHERIC PRESSURE
! ALONG ANOTHER (SOMETIMES IDENTICAL) IRREVERSIBLE MOIST ADIABAT.
! REMARKS :
! - FOR THE FIRST STEP THE SYMETRIC FORM OF THE MOIST ENTROPY
! PROPOSED BY P. MARQUET IS USED IN ORDER TO ALLOW A MIX OF LIQUID
! AND ICE WATER IN THE ATMOSPHERIC STATE ;
! - FOR THE TWO LAST STEPS, RATHER THAN THE USUAL NEGLECTION
! OF THE TERM MULTIPLIED BY CP OF THE CONDENSATE, THE ROUTINE'S
! AUTHOR DERIVED A QUASI EXACT AND NOT TOO EXPENSIVE ANALYTICAL
! APPROXIMATION FOR IT ;
! - FOR THE SAME STEPS, THE GUESSES OF THE NEWTON LOOP ARE
! OBTAINED BY VERTICAL EXTRAPOLATION OF A LINEAR LOCAL APPROXIMATION
! OF THE MOIST ADIABATS.
!
! Auteur/author: 92-09, J.F. Geleyn.
!
! Modifications.
! --------------
! 96-04, J. Calvo: Introduced a minimun in RH instead of a mini-
! mun in PQV. Added a security threshold in the
! calculation of the triple  point pressure
! first guess.
! --------------------------------------------------------------
! En entree:
! En sortie:
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RCS
USE const_ther, ONLY : RCW
USE const_ther, ONLY : RD
USE const_ther, ONLY : RESTT
USE const_ther, ONLY : RKAPPA
USE const_ther, ONLY : RTT
USE const_ther, ONLY : RV, NBITER
implicit none
INTEGER(KIND=JPIM) :: JIT
REAL(KIND=JPRB) :: ZCPLNTT
REAL(KIND=JPRB) :: ZCWS
REAL(KIND=JPRB) :: ZDELTA
REAL(KIND=JPRB) :: ZDF
REAL(KIND=JPRB) :: ZDLEW
REAL(KIND=JPRB) :: ZDLSTT
REAL(KIND=JPRB) :: ZE
REAL(KIND=JPRB) :: ZEPSP
REAL(KIND=JPRB) :: ZEPSRH
REAL(KIND=JPRB) :: ZEW
REAL(KIND=JPRB) :: ZF
REAL(KIND=JPRB) :: ZKAPPA
REAL(KIND=JPRB) :: ZKDI
REAL(KIND=JPRB) :: ZKDW
REAL(KIND=JPRB) :: ZKNI
REAL(KIND=JPRB) :: ZKNW
REAL(KIND=JPRB) :: ZLH
REAL(KIND=JPRB) :: ZLHZ
REAL(KIND=JPRB) :: ZLHZI
REAL(KIND=JPRB) :: ZLHZW
REAL(KIND=JPRB) :: ZLSTC
REAL(KIND=JPRB) :: ZLSTT
REAL(KIND=JPRB) :: ZLSTTI
REAL(KIND=JPRB) :: ZLSTTW
REAL(KIND=JPRB) :: ZPRS
REAL(KIND=JPRB) :: ZQI
REAL(KIND=JPRB) :: ZQL
REAL(KIND=JPRB) :: ZQV
REAL(KIND=JPRB) :: ZQVSAT
REAL(KIND=JPRB) :: ZRDSV
REAL(KIND=JPRB) :: ZRI
REAL(KIND=JPRB) :: ZRL
REAL(KIND=JPRB) :: ZRS
REAL(KIND=JPRB) :: ZRV
REAL(KIND=JPRB) :: ZTIN
REAL(KIND=JPRB) :: ZTMAX
REAL(KIND=JPRB) :: ZTMIN,folh,qs,es,fodles,thetapw

REAL(KIND=JPRB) pp,pt,pqv,pql,pqi
REAL(KIND=JPRB) zrt,zcpt,zrrt,zs1,zcons,ztiter,zdel,zs2,zfunct,zpiter
!
! *
! ------------------------------------------------------------------
! I - CALCUL DES const_ther DERIVEES DE CELLES ISSUES DE YOMCST ET
! const_ther DE SECURITE.
!
! COMPUTATION OF CONSTANTS DERIVED FROM THOSE CONTAINED IN
! YOMCST AND SECURITY CONSTANTS.
!
zrdsv=rd/rv
zlsttw= folh (rtt,0._JPRB)/rtt+rcw*rv/( folh (rtt,0._JPRB)/rtt)
zlstti= folh (rtt,1._JPRB)/rtt+rcs*rv/( folh (rtt,1._JPRB)/rtt)
zlhzw= folh (0._JPRB,0._JPRB)
zlhzi= folh (0._JPRB,1._JPRB)
zknw=restt* folh (rtt,0._JPRB)/(rv*rtt)
zkni=restt* folh (rtt,1._JPRB)/(rv*rtt)
zkdw=rkappa*restt*( folh (rtt,0._JPRB)/(rv*rtt))**2
zkdi=rkappa*restt*( folh (rtt,1._JPRB)/(rv*rtt))**2
zcplntt=rcpd*log(rtt)
!
zepsp=10.
zepsrh=0.001
ztmin=155.
ztmax=355.
!
!
! *
! ------------------------------------------------------------------
! II - CALCUL DE LA TEMPERATURE DE SATURATION (EN GENERAL MAIS PAS
! FORCEMENT TEMPERATURE DU POINT DE CONDENSATION). LE RAPPORT DE
! MELANGE TOTAL ET LA TEMPERATURE POTENTIELLE HUMIDE -REVERSIBLE-
! SONT GARDES CONSTANTS DURANT L'OPERATION.
!
! COMPUTATION OF THE SATURATION TEMPERATURE (IN GENERAL BUT NOT
! SYSTEMATICALLY LIFTING CONDENSATION TEMPERATURE). THE TOTAL MIXING
! RATIO AND THE MOIST -REVERSIBLE- POTENTIAL TEMPERATURE ARE KEPT
! CONSTANT DURING THE PROCESS.
!
! - TEMPORAIRES .
!
! ZRT        : RAPPORT DE MELANGE TOTAL DE L'EAU.
! : TOTAL WATER MIXING RATIO.
! ZCPT       : PARTIE "CP" DU "KAPPA" IMPLICITE DE LA TEMP. CONSERVEE.
! : "CP" PART OF THE IMPLICIT "KAPPA" OF THE CONSERVED TEMP..
! ZRRT       : PARTIE "R" DU "KAPPA" IMPLICITE DE LA TEMP. CONSERVEE.
! : "R" PART OF THE IMPLICIT "KAPPA" OF THE CONSERVED TEMP..
! ZS1        : EXPRESSION DE L'ENTROPIE ASSOCIE A LA TEMP. CONSERVEE.
! : ENTROPY'S EXPRESSION LINKED TO THE CONSERVED TEMPERATURE.
! ZCONS      : CONSTANTE AUXILIAIRE POUR LA BOUCLE DE NEWTON.
! : AUXILIARY CONSTANT FOR THE NEWTON LOOP.
! ZTITER     : EBAUCHE POUR LA SOLUTION DE LA BOUCLE DE NEWTON EN TEMP..
! : FIRST GUESS FOR THE SOLUTION OF THE NEWTON LOOP ON TEMP..
! ZQVSAT     :
! : SATURATED SPECIFIC HUMIDITY
!
! CALCULS PRELIMINAIRES.
! PRELIMINARY COMPUTATIONS.
!
!
! SECURITES.
! SECURITIES.
!
! QVSAT CALCULATION DEPENING ON THE SNOW OPTION.
!
zdelta=max(0._JPRB,sign(1._JPRB,rtt-pt))
!
zql=max(0._JPRB,pql)
zqi=max(0._JPRB,pqi)
ztin=max(ztmin,min(ztmax,pt))
zprs=max(zepsp,pp)
zqvsat=qs(ztin,zprs)
zqv=max(zepsrh*zqvsat,pqv)
!
zrv=zqv/(1._JPRB-zqv-zql-zqi)
zrl=zql/(1._JPRB-zqv-zql-zqi)
zri=zqi/(1._JPRB-zqv-zql-zqi)
zrt=zrv+zrl+zri
zcpt=rcpd+rcpv*zrt
zrrt=rd+rv*zrt
ze=(zrv*zprs)/(zrv+zrdsv)
zs1=zcpt*log(ztin)-rd*log(zprs-ze)-rv*zrt &
& *log(ze)-( folh (ztin,0._JPRB)*zrl+ folh (ztin,1._JPRB)*zri)/ztin
zcons=zs1+rd*log(zrdsv/zrt)
ztiter=ztin
!
! BOUCLE DE NEWTON.
! NEWTON LOOP.
!
do jit=1,nbiter
    !
    ! CALCULS DEPENDANT DE L'OPTION NEIGE.
    ! SNOW OPTION DEPENDENT CALCULATIONS.
    !
    zdelta=max(0._JPRB,sign(1._JPRB,rtt-ztiter))
    !
    zew= es (ztiter)
    zdlew= fodles (ztiter)
    zf=zcons+zrrt*log(zew)-zcpt*log(ztiter)
    zdf=zrrt*zdlew-zcpt/ztiter
    ztiter=ztiter-zf/zdf
enddo
!
! *
! ------------------------------------------------------------------
! III - CALCUL DE LA PRESSION CORRESPONDANT AU POINT TRIPLE LE LONG
! DE L'ADIABATIQUE SATUREE IRREVERSIBLE PASSANT PAR LE POINT CALCULE
! PRECEDEMMENT. DANS LE CAS "LNEIGE=.T." LA TEMPERATURE DU POINT EN
! QUESTION DETERMINE LE CHOIX DES PARAMETRES LIES A "L" ET "CP".
!
! COMPUTATION OF PRESSURE CORRESPONDING TO THE TRIPLE POINT ON
! THE IRREVERSIBLE SATURATED ADIABAT PASSING THROUGH THE PREVIOUSLY
! OBTAINED POINT. IN THE "LNEIGE=.T." CASE THE LATTER'S TEMPERATURE
! DETERMINES THE CHOICE OF THE PARAMETERS LINKED TO "L" AND "CP".
!
!
! - TEMPORAIRES .
!
! ZDEL       : "MEMOIRE" DE LA VALEUR ZDELTA (EAU 0 / GLACE 1).
! : "MEMORY" OF THE ZDELTA (WATER 0 / ICE 1) VALUE.
! ZFUNCT     : EXPRESSION UTILISEE DANS LA BOUCLE DE NEWTON.
! : FUNCTIONAL EXPRESSION USED IN THE NEWTON LOOP.
! ZS2        : EXPRESSION DE LA PSEUDO ENTROPIE DE L'AD. IRREVERSIBLE.
! : PSEUDO ENTROPY'S EXPRESSION FOR THE IRREVERSIBLE AD..
! ZPITER     : EBAUCHE POUR LA SOLUTION DE LA BOUCLE DE NEWTON EN PRES..
! : FIRST GUESS FOR THE SOLUTION OF THE NEWTON LOOP ON PRES..
!
! CALCULS PRELIMINAIRES.
! PRELIMINARY COMPUTATIONS.
!
!
! CALCULS DEPENDANT DE L'OPTION NEIGE.
! SNOW OPTION DEPENDENT CALCULATIONS.
!
zdelta=max(0._JPRB,sign(1._JPRB,rtt-ztiter))
!
zdel=zdelta
zew= es (ztiter)
zlstt=zlsttw+zdelta*(zlstti-zlsttw)
zcws=rcw+zdelta*(rcs-rcw)
zlstc= folh (ztiter,zdelta)/ztiter+zcws*rv &
& /( folh (ztiter,zdelta)/ztiter)
zfunct=zrdsv*restt*zlstt
zs2=zs1+zrt*(zlstc+rv*log(zew)-rcpv &
& *log(ztiter))
zcons=zs2-zcplntt
zkappa=rkappa*(1._JPRB+zrt* folh (ztiter,zdelta)/(rd &
& *ztiter))/(1._JPRB+rkappa*zrt &
& * folh (ztiter,zdelta)**2/(rd*rv*ztiter**2))
zpiter=(zrdsv*zew/zrt)*(rtt/ztiter)**(1._JPRB/zkappa) &
& -restt
zpiter=max(zpiter,zepsp)
!
! BOUCLE DE NEWTON (UNE ITERATION DE PLUS POUR P QUE POUR T).
! NEWTON LOOP (ONE MORE ITERATION FOR P THAN FOR T).
!
do jit=1,nbiter+1
    zf=zcons+rd*log(zpiter)-zfunct/zpiter
    zdf=(rd*zpiter+zfunct)/zpiter**2
    zpiter=zpiter-zf/zdf
enddo
!
! RETOUR A LA PRESSION REELLE.
! RETURN TO THE REAL PRESSURE.
!
zpiter=zpiter+restt
!
! *
! ------------------------------------------------------------------
! IV - CALCUL DE LA TEMPERATURE CORRESPONDANT A P STANDARD LE LONG
! DE L'ADIABATIQUE SATUREE IRREVERSIBLE PASSANT PAR LE POINT CALCULE
! PRECEDEMMENT. DANS LE CAS "LNEIGE=.T." LA PRESSION DU POINT EN
! QUESTION DETERMINE LE CHOIX DES PARAMETRES LIES A "L" ET "CP".
!
! COMPUTATION OF THE TEMPERATURE CORRESPONDING TO THE STD. P ON
! THE IRREVERSIBLE SATURATED ADIABAT PASSING THROUGH THE PREVIOUSLY
! OBTAINED POINT. IN THE "LNEIGE=.T." CASE THE LATTER'S PRESSURE
! DETERMINES THE CHOICE OF THE PARAMETERS LINKED TO "L" AND "CP".
!
! CALCULS PRELIMINAIRES.
! PRELIMINARY COMPUTATIONS.
!
!
! CALCULS DEPENDANT DE L'OPTION NEIGE.
! SNOW OPTION DEPENDENT CALCULATIONS.
!
zdelta=max(0._JPRB,sign(1._JPRB,zpiter-ratm))
!
zdlstt=(zdelta-zdel)*(zlstti-zlsttw)
zdel=zdelta
zs2=zs2+zdlstt*zrdsv*restt/(zpiter-restt)
zkappa=rkappa*(1._JPRB+(zknw+zdelta*(zkni-zknw))/zpiter)/(1._JPRB &
& +(zkdw+zdelta*(zkdi-zkdw))/zpiter)
ztiter=rtt*(ratm/zpiter)**zkappa
!
! BOUCLE DE NEWTON.
! NEWTON LOOP.
!
do jit=1,nbiter
    zew= es(ztiter)
    zcws=rcw+zdel*(rcs-rcw)
    zlhz=zlhzw+zdel*(zlhzi-zlhzw)
    zlh= folh (ztiter,zdel)
    zlstc=zlh/ztiter+zcws*rv/(zlh/ztiter)
    zrs=zrdsv*zew/(ratm-zew)
    zf=zs2-rcpd*log(ztiter)+rd*log(ratm-zew)-zrs*zlstc
    zdf=-rcpd/ztiter-zrs*((ratm/(ratm-zew))*zlstc*zlh/(rv &
&     *ztiter**2)+zcws*rv*zlhz/zlh**2+(rcpv-zcws) &
&     /ztiter)
    ztiter=ztiter-zf/zdf
enddo
!
! STOCKAGE DU RESULTAT.
! RESULT'S STORAGE.
!
thetapw=ztiter
end
function thetav(pp,pt,pqv)
! --------------------------------------------------------------
! **** *thetav* Fonction température virtuelle potentielle.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   thetav en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RD
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: thetav,tv

thetav=tv(pt,pqv)*(ratm/pp)**(rd/rcpd)
end
function thetal_KE(pp,pt,pqv,pqc)
! --------------------------------------------------------------
! **** *thetal* Fonction température potentielle avec prise en compte de la flottabilité des condensats.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
!   Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press, 200 Madison Avenue, New York.
!   thetal calculé ici est celui associé à une transformation adiabatique humide réversible.
!   Si pqc est non nul, il est donc plus consistant d'avoir pqv=qsat.
! Externes:
! Auteur/author:   2001-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
!   pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie:
!   thetal en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RV
USE const_ther, ONLY : RTT
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: pqc
REAL(KIND=JPRB) :: thetal_KE,FOLH
REAL(KIND=JPRB) :: zrt,zrl,ZKAPPA,ZGAMMA,ZDELARG,ZLV,zmult1,zmult2,zmult3
!
!-------------------------------------------------
! zrt: rapport de mélange total: vapeur + liq + glace + pluie + ...
!-------------------------------------------------
!
zrt=(pqv+pqc)/(1._JPRB-pqv-pqc)
!
!-------------------------------------------------
! zrl: rapport de mélange des condensats.
!-------------------------------------------------
!
zrl=pqc/(1._JPRB-pqv-pqc)
!
!-------------------------------------------------
! Kappa equ. (4.5.16) p122 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zkappa=(rd+zrt*rv)/(rcpd+zrt*rcpv)
!
!-------------------------------------------------
! Gamma equ. (4.5.16) p122 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zgamma=zrt*rv/(rcpd+zrt*rcpv)
!
!-------------------------------------------------
! zlv: chaleur latente.
!-------------------------------------------------
!
zdelarg=max(0._JPRB,sign(1._JPRB,rtt-pt))
zlv=folh(pt,zdelarg)
!
!-------------------------------------------------
! thetal equ. (4.5.15) p121 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zmult1=(1._JPRB-zrl/(rd/rv+zrt))**zkappa
if(zrl < zrt) then
    zmult2=(1._JPRB-zrl/zrt)**(-zgamma)
else
    zmult2=1._JPRB
endif
zmult3=exp(-zlv*zrl/((rcpd+zrt*rcpv)*pt))
thetal_KE=pt*(ratm/pp)**zkappa &
& *zmult1*zmult2*zmult3
end
function thetavl(pp,pt,pqv,pqc)
! --------------------------------------------------------------
! **** *thetavl* Fonction température virtuelle potentielle avec prise en compte de la flottabilité des condensats.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
!   Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press, 200 Madison Avenue, New York.
!   Thetavl calculé ici est celui associé à une transformation adiabatique humide réversible.
!   Si pqc est non nul, il est donc plus consistant d'avoir pqv=qsat.
! Externes:
! Auteur/author:   2001-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
!   pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie:
!   thetavl en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RATM
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RV
USE const_ther, ONLY : RTT
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: pqc
REAL(KIND=JPRB) :: thetavl,tv,FOLH
REAL(KIND=JPRB) :: zrt,zrl,ZKAPPA,ZGAMMA,ZDELARG,ZLV,zmult1,zmult2,zmult3,zmult4
!
!-------------------------------------------------
! zrt: rapport de mélange total: vapeur + liq + glace + pluie + ...
!-------------------------------------------------
!
zrt=(pqv+pqc)/(1._JPRB-pqv-pqc)
!
!-------------------------------------------------
! zrl: rapport de mélange des condensats.
!-------------------------------------------------
!
zrl=pqc/(1._JPRB-pqv-pqc)
!
!-------------------------------------------------
! Kappa equ. (4.5.16) p122 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zkappa=(rd+zrt*rv)/(rcpd+zrt*rcpv)
!
!-------------------------------------------------
! Gamma equ. (4.5.16) p122 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zgamma=zrt*rv/(rcpd+zrt*rcpv)
!
!-------------------------------------------------
! zlv: chaleur latente.
!-------------------------------------------------
!
zdelarg=max(0._JPRB,sign(1._JPRB,rtt-pt))
zlv=folh(pt,zdelarg)
!
!-------------------------------------------------
! Thetavl equ. (4.5.18) p122 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zmult1=(1._JPRB-zrl/(1._JPRB+zrt))
zmult2=(1._JPRB-zrl/(rd/rv+zrt))**(zkappa-1._JPRB)
if(zrl < zrt) then
    zmult3=(1._JPRB-zrl/zrt)**(-zgamma)
else
    zmult3=1._JPRB
endif
zmult4=exp(-zlv*zrl/((rcpd+zrt*rcpv)*pt))
thetavl=tv(pt,pqv)*(ratm/pp)**zkappa &
& *zmult1*zmult2*zmult3*zmult4
end
function tv(pt,pqv)
! --------------------------------------------------------------
! **** *tv* Fonction température virtuelle, aussi appelée température de densité.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   tv en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RD
USE const_ther, ONLY : RV
implicit none
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: zrv
REAL(KIND=JPRB) :: PT,tv
!
!-------------------------------------------------
! Calcul des rapports de mélange.
!-------------------------------------------------
!
zrv=pqv/(1._JPRB-pqv)
!
!-------------------------------------------------
! Expression de Tv.
!-------------------------------------------------
!
tv=pt*(1._JPRB+zrv*rv/rd)/(1._JPRB+zrv)
end
function wetpoint(pp,pt,pqv)
! --------------------------------------------------------------
! **** *wetpoint* TEMPERATURE PSEUDO-ADIABATIQUE DU THERMOMETRE MOUILLE (point "bleu").
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pp pression en Pa.
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie:
!   wetpoint (K).
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
implicit none
REAL(KIND=JPRB) :: PP
REAL(KIND=JPRB) :: PQV
REAL(KIND=JPRB) :: PT
REAL(KIND=JPRB) :: ZPCOND
REAL(KIND=JPRB) :: ZTCOND,wetpoint,t_evol_ad_hum

!
!-------------------------------------------------
! On cherche le point de condensation.
!-------------------------------------------------
!
call point_condens(pt,pqv,pp,ztcond,zpcond)
!
!-------------------------------------------------
! On revient au niveau courant
! selon une adiabatique humide.
!-------------------------------------------------
!
wetpoint=t_evol_ad_hum(ztcond,zpcond,pp)
end
function wetpoint_arp(pp,pt,pqv,pql,pqi)
! --------------------------------------------------------------
! **** *wetpoint_arp* TEMPERATURE PSEUDO-ADIABATIQUE DU THERMOMETRE MOUILLE (point "bleu").
! --------------------------------------------------------------
! Sujet:
! CALCUL DE LA TEMPERATURE PSEUDO-ADIABATIQUE DU THERMOMETRE MOUILLE.
! Arguments explicites:
! Arguments implicites:
!
! Methode.
! --------
!
! CETTE ROUTINE N'A QU'UNE DIMENSION POUR SES VARIABLES D'ENTREE
! AFIN D'ETRE LA PLUS GENERALE POSSIBLE (UTILISATION SUR LES NIVEAUX
! DU MODELE COMME DU POST-PROCESSING, PAR EXEMPLE). TOUT ETAT DE
! L'AIR REALISTE EST ADMIS EN ENTREE ET L'ALGORITHME PREND EN COMPTE
! AUTOMATIQUEMENT UNE POSSIBLE TRANSITION DE PHASE LIQUIDE/GLACE.
! TROIS EQUATIONS IMPLICITES SONT RESOLUES PAR METHODE DE NEWTON:
! - RECHERCHE DU POINT DE SATURATION D'ENTROPIE EGALE PAR
! TRANSFORMATION REVERSIBLE ;
! - RECHERCHE DU POINT DE TEMPERATURE EGALE A CELLE DU POINT
! TRIPLE LE LONG DE L'ADIABATIQUE SATUREE IRREVERSIBLE ;
! - RECHERCHE DU POINT DE PRESSION EGALE A LA REFERENCE
! ATMOSPHERIQUE LE LONG D'UNE AUTRE (PARFOIS LA MEME) ADIABATIQUE
! IRREVERSIBLE.
! REMARQUES :
! - POUR LA PREMIERE ETAPE LA FORME SYMETRIQUE DE L'ENTROPIE
! HUMIDE PROPOSEE PAR P. MARQUET EST UTILISEE AFIN DE PERMETTRE UN
! MELANGE DE PHASES LIQUIDE ET GLACE DANS L'ETAT DE L'AIR ;
! - POUR LES DEUX DERNIERES ETAPES, PLUTOT QUE DE NEGLIGER
! COMME DE COUTUME LE TERME CONTENANT LE CP DU CONDENSAT, L'AUTEUR
! DE LA ROUTINE EN A DERIVE UNE APPROXIMATION QUASI-EXACTE ET PLUTOT
! BON MARCHE ;
! - POUR CES DEUX MEMES ETAPES, LES EBAUCHES DES BOUCLES DE
! NEWTON SONT OBTENUES PAR EXTRAPOLATION D'UNE LINEARISATION LOCALE
! APPROCHEE DES EQUATIONS ADIABATIQUE SATUREES.
!
! THIS ROUTINE HAS ONLY ONE DIMENSIONAL INPUT/OUTPUT ARRAYS IN
! ORDER TO BE THE MOST GENERAL POSSIBLE (USE ON MODEL OR ON POST-
! PROCESSING LEVELS, FOR EXAMPLE). ALL POSSIBLE REALISTIC INPUT
! STATES ARE ALLOWED AND THE ALGORITHM AUTOMATICALLY TAKES INTO
! ACCOUNT THE POTENTIAL LIQUID/ICE WATER TRANSITION.
! THREE IMPLICIT EQUATIONS ARE SOLVED BY NEWTON METHODS :
! - SEARCH OF THE SATURATION POINT OF EQUAL ENTROPY UNDER A
! REVERSIBLE TRANSFORM ;
! - SEARCH OF THE POINT OF TEMPERATURE EQUAL TO THAT OF THE
! TRIPLE POINT ALONG THE IRREVERSIBLE MOIST ADIABAT ;
! - SEARCH OF THE POINT OF REFERENCE ATMOSPHERIC PRESSURE
! ALONG ANOTHER (SOMETIMES IDENTICAL) IRREVERSIBLE MOIST ADIABAT.
! REMARKS :
! - FOR THE FIRST STEP THE SYMETRIC FORM OF THE MOIST ENTROPY
! PROPOSED BY P. MARQUET IS USED IN ORDER TO ALLOW A MIX OF LIQUID
! AND ICE WATER IN THE ATMOSPHERIC STATE ;
! - FOR THE TWO LAST STEPS, RATHER THAN THE USUAL NEGLECTION
! OF THE TERM MULTIPLIED BY CP OF THE CONDENSATE, THE ROUTINE'S
! AUTHOR DERIVED A QUASI EXACT AND NOT TOO EXPENSIVE ANALYTICAL
! APPROXIMATION FOR IT ;
! - FOR THE SAME STEPS, THE GUESSES OF THE NEWTON LOOP ARE
! OBTAINED BY VERTICAL EXTRAPOLATION OF A LINEAR LOCAL APPROXIMATION
! OF THE MOIST ADIABATS.
!
! Auteur/author: 92-09, J.F. Geleyn.
!
! Modifications.
! --------------
! 96-04, J. Calvo: Introduced a minimun in RH instead of a mini-
! mun in PQV. Added a security threshold in the
! calculation of the triple  point pressure
! first guess.
! --------------------------------------------------------------
! En entree:
! En sortie:
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RCPD
USE const_ther, ONLY : RCPV
USE const_ther, ONLY : RCS
USE const_ther, ONLY : RCW
USE const_ther, ONLY : RD
USE const_ther, ONLY : RESTT
USE const_ther, ONLY : RKAPPA
USE const_ther, ONLY : RTT
USE const_ther, ONLY : RV,NBITER
implicit none
INTEGER(KIND=JPIM) :: JIT
REAL(KIND=JPRB) :: ZCPLNTT
REAL(KIND=JPRB) :: ZCWS
REAL(KIND=JPRB) :: ZDELTA
REAL(KIND=JPRB) :: ZDF
REAL(KIND=JPRB) :: ZDLEW
REAL(KIND=JPRB) :: ZDLSTT
REAL(KIND=JPRB) :: ZE
REAL(KIND=JPRB) :: ZEPSP
REAL(KIND=JPRB) :: ZEPSRH
REAL(KIND=JPRB) :: ZEW
REAL(KIND=JPRB) :: ZF
REAL(KIND=JPRB) :: ZKAPPA
REAL(KIND=JPRB) :: ZKDI
REAL(KIND=JPRB) :: ZKDW
REAL(KIND=JPRB) :: ZKNI
REAL(KIND=JPRB) :: ZKNW
REAL(KIND=JPRB) :: ZLH
REAL(KIND=JPRB) :: ZLHZ
REAL(KIND=JPRB) :: ZLHZI
REAL(KIND=JPRB) :: ZLHZW
REAL(KIND=JPRB) :: ZLSTC
REAL(KIND=JPRB) :: ZLSTT
REAL(KIND=JPRB) :: ZLSTTI
REAL(KIND=JPRB) :: ZLSTTW
REAL(KIND=JPRB) :: ZPRS
REAL(KIND=JPRB) :: ZQI
REAL(KIND=JPRB) :: ZQL
REAL(KIND=JPRB) :: ZQV
REAL(KIND=JPRB) :: ZQVSAT
REAL(KIND=JPRB) :: ZRDSV
REAL(KIND=JPRB) :: ZRI
REAL(KIND=JPRB) :: ZRL
REAL(KIND=JPRB) :: ZRS
REAL(KIND=JPRB) :: ZRV
REAL(KIND=JPRB) :: ZTIN
REAL(KIND=JPRB) :: ZTMAX
REAL(KIND=JPRB) :: ZTMIN,wetpoint_arp

REAL(KIND=JPRB) pp,pt,pqv,pql,pqi,folh,qs,es,fodles
REAL(KIND=JPRB) zrt,zcpt,zrrt,zs1,zcons,ztiter,zdel,zs2,zfunct,zpiter
!
! *
! ------------------------------------------------------------------
! I - CALCUL DES const_ther DERIVEES DE CELLES ISSUES DE YOMCST ET
! const_ther DE SECURITE.
!
! COMPUTATION OF CONSTANTS DERIVED FROM THOSE CONTAINED IN
! YOMCST AND SECURITY CONSTANTS.
!
zrdsv=rd/rv
zlsttw= folh (rtt,0._JPRB)/rtt+rcw*rv/( folh (rtt,0._JPRB)/rtt)
zlstti= folh (rtt,1._JPRB)/rtt+rcs*rv/( folh (rtt,1._JPRB)/rtt)
zlhzw= folh (0._JPRB,0._JPRB)
zlhzi= folh (0._JPRB,1._JPRB)
zknw=restt* folh (rtt,0._JPRB)/(rv*rtt)
zkni=restt* folh (rtt,1._JPRB)/(rv*rtt)
zkdw=rkappa*restt*( folh (rtt,0._JPRB)/(rv*rtt))**2
zkdi=rkappa*restt*( folh (rtt,1._JPRB)/(rv*rtt))**2
zcplntt=rcpd*log(rtt)
!
zepsp=10.
zepsrh=0.001
ztmin=155.
ztmax=355.
!
!
! *
! ------------------------------------------------------------------
! II - CALCUL DE LA TEMPERATURE DE SATURATION (EN GENERAL MAIS PAS
! FORCEMENT TEMPERATURE DU POINT DE CONDENSATION). LE RAPPORT DE
! MELANGE TOTAL ET LA TEMPERATURE POTENTIELLE HUMIDE -REVERSIBLE-
! SONT GARDES CONSTANTS DURANT L'OPERATION.
!
! COMPUTATION OF THE SATURATION TEMPERATURE (IN GENERAL BUT NOT
! SYSTEMATICALLY LIFTING CONDENSATION TEMPERATURE). THE TOTAL MIXING
! RATIO AND THE MOIST -REVERSIBLE- POTENTIAL TEMPERATURE ARE KEPT
! CONSTANT DURING THE PROCESS.
!
! - TEMPORAIRES .
!
! ZRT        : RAPPORT DE MELANGE TOTAL DE L'EAU.
! : TOTAL WATER MIXING RATIO.
! ZCPT       : PARTIE "CP" DU "KAPPA" IMPLICITE DE LA TEMP. CONSERVEE.
! : "CP" PART OF THE IMPLICIT "KAPPA" OF THE CONSERVED TEMP..
! ZRRT       : PARTIE "R" DU "KAPPA" IMPLICITE DE LA TEMP. CONSERVEE.
! : "R" PART OF THE IMPLICIT "KAPPA" OF THE CONSERVED TEMP..
! ZS1        : EXPRESSION DE L'ENTROPIE ASSOCIE A LA TEMP. CONSERVEE.
! : ENTROPY'S EXPRESSION LINKED TO THE CONSERVED TEMPERATURE.
! ZCONS      : CONSTANTE AUXILIAIRE POUR LA BOUCLE DE NEWTON.
! : AUXILIARY CONSTANT FOR THE NEWTON LOOP.
! ZTITER     : EBAUCHE POUR LA SOLUTION DE LA BOUCLE DE NEWTON EN TEMP..
! : FIRST GUESS FOR THE SOLUTION OF THE NEWTON LOOP ON TEMP..
! ZQVSAT     :
! : SATURATED SPECIFIC HUMIDITY
!
! CALCULS PRELIMINAIRES.
! PRELIMINARY COMPUTATIONS.
!
!
! SECURITES.
! SECURITIES.
!
! QVSAT CALCULATION DEPENING ON THE SNOW OPTION.
!
zdelta=max(0._JPRB,sign(1._JPRB,rtt-pt))
!
zql=max(0._JPRB,pql)
zqi=max(0._JPRB,pqi)
ztin=max(ztmin,min(ztmax,pt))
zprs=max(zepsp,pp)
zqvsat=qs(ztin,zprs)
zqv=max(zepsrh*zqvsat,pqv)
!
zrv=zqv/(1._JPRB-zqv-zql-zqi)
zrl=zql/(1._JPRB-zqv-zql-zqi)
zri=zqi/(1._JPRB-zqv-zql-zqi)
zrt=zrv+zrl+zri
zcpt=rcpd+rcpv*zrt
zrrt=rd+rv*zrt
ze=(zrv*zprs)/(zrv+zrdsv)
zs1=zcpt*log(ztin)-rd*log(zprs-ze)-rv*zrt &
& *log(ze)-( folh (ztin,0._JPRB)*zrl+ folh (ztin,1._JPRB)*zri)/ztin
zcons=zs1+rd*log(zrdsv/zrt)
ztiter=ztin
!
! BOUCLE DE NEWTON.
! NEWTON LOOP.
!
do jit=1,nbiter
    !
    ! CALCULS DEPENDANT DE L'OPTION NEIGE.
    ! SNOW OPTION DEPENDENT CALCULATIONS.
    !
    zdelta=max(0._JPRB,sign(1._JPRB,rtt-ztiter))
    !
    zew= es (ztiter)
    zdlew= fodles (ztiter)
    zf=zcons+zrrt*log(zew)-zcpt*log(ztiter)
    zdf=zrrt*zdlew-zcpt/ztiter
    ztiter=ztiter-zf/zdf
enddo
!
! *
! ------------------------------------------------------------------
! III - CALCUL DE LA PRESSION CORRESPONDANT AU POINT TRIPLE LE LONG
! DE L'ADIABATIQUE SATUREE IRREVERSIBLE PASSANT PAR LE POINT CALCULE
! PRECEDEMMENT. DANS LE CAS "LNEIGE=.T." LA TEMPERATURE DU POINT EN
! QUESTION DETERMINE LE CHOIX DES PARAMETRES LIES A "L" ET "CP".
!
! COMPUTATION OF PRESSURE CORRESPONDING TO THE TRIPLE POINT ON
! THE IRREVERSIBLE SATURATED ADIABAT PASSING THROUGH THE PREVIOUSLY
! OBTAINED POINT. IN THE "LNEIGE=.T." CASE THE LATTER'S TEMPERATURE
! DETERMINES THE CHOICE OF THE PARAMETERS LINKED TO "L" AND "CP".
!
! - TEMPORAIRES .
!
! ZDEL       : "MEMOIRE" DE LA VALEUR ZDELTA (EAU 0 / GLACE 1).
! : "MEMORY" OF THE ZDELTA (WATER 0 / ICE 1) VALUE.
! ZFUNCT     : EXPRESSION UTILISEE DANS LA BOUCLE DE NEWTON.
! : FUNCTIONAL EXPRESSION USED IN THE NEWTON LOOP.
! ZS2        : EXPRESSION DE LA PSEUDO ENTROPIE DE L'AD. IRREVERSIBLE.
! : PSEUDO ENTROPY'S EXPRESSION FOR THE IRREVERSIBLE AD..
! ZPITER     : EBAUCHE POUR LA SOLUTION DE LA BOUCLE DE NEWTON EN PRES..
! : FIRST GUESS FOR THE SOLUTION OF THE NEWTON LOOP ON PRES..
!
! CALCULS PRELIMINAIRES.
! PRELIMINARY COMPUTATIONS.
!
!
! CALCULS DEPENDANT DE L'OPTION NEIGE.
! SNOW OPTION DEPENDENT CALCULATIONS.
!
zdelta=max(0._JPRB,sign(1._JPRB,rtt-ztiter))
!
zdel=zdelta
zew= es (ztiter)
zlstt=zlsttw+zdelta*(zlstti-zlsttw)
zcws=rcw+zdelta*(rcs-rcw)
zlstc= folh (ztiter,zdelta)/ztiter+zcws*rv &
& /( folh (ztiter,zdelta)/ztiter)
zfunct=zrdsv*restt*zlstt
zs2=zs1+zrt*(zlstc+rv*log(zew)-rcpv &
& *log(ztiter))
zcons=zs2-zcplntt
zkappa=rkappa*(1._JPRB+zrt* folh (ztiter,zdelta)/(rd &
& *ztiter))/(1._JPRB+rkappa*zrt &
& * folh (ztiter,zdelta)**2/(rd*rv*ztiter**2))
zpiter=(zrdsv*zew/zrt)*(rtt/ztiter)**(1._JPRB/zkappa) &
& -restt
zpiter=max(zpiter,zepsp)
!
! BOUCLE DE NEWTON (UNE ITERATION DE PLUS POUR P QUE POUR T).
! NEWTON LOOP (ONE MORE ITERATION FOR P THAN FOR T).
!
do jit=1,nbiter+1
    zf=zcons+rd*log(zpiter)-zfunct/zpiter
    zdf=(rd*zpiter+zfunct)/zpiter**2
    zpiter=zpiter-zf/zdf
enddo
!
! RETOUR A LA PRESSION REELLE.
! RETURN TO THE REAL PRESSURE.
!
zpiter=zpiter+restt
!
! *
! ------------------------------------------------------------------
! IV - CALCUL DE LA TEMPERATURE CORRESPONDANT A P STANDARD LE LONG
! DE L'ADIABATIQUE SATUREE IRREVERSIBLE PASSANT PAR LE POINT CALCULE
! PRECEDEMMENT. DANS LE CAS "LNEIGE=.T." LA PRESSION DU POINT EN
! QUESTION DETERMINE LE CHOIX DES PARAMETRES LIES A "L" ET "CP".
!
! COMPUTATION OF THE TEMPERATURE CORRESPONDING TO THE STD. P ON
! THE IRREVERSIBLE SATURATED ADIABAT PASSING THROUGH THE PREVIOUSLY
! OBTAINED POINT. IN THE "LNEIGE=.T." CASE THE LATTER'S PRESSURE
! DETERMINES THE CHOICE OF THE PARAMETERS LINKED TO "L" AND "CP".
!
! CALCULS PRELIMINAIRES.
! PRELIMINARY COMPUTATIONS.
!
!
! CALCULS DEPENDANT DE L'OPTION NEIGE.
! SNOW OPTION DEPENDENT CALCULATIONS.
!
zdelta=max(0._JPRB,sign(1._JPRB,zpiter-pp))
!
zdlstt=(zdelta-zdel)*(zlstti-zlsttw)
zdel=zdelta
zs2=zs2+zdlstt*zrdsv*restt/(zpiter-restt)
zkappa=rkappa*(1._JPRB+(zknw+zdelta*(zkni-zknw))/zpiter)/(1._JPRB &
& +(zkdw+zdelta*(zkdi-zkdw))/zpiter)
ztiter=rtt*(pp/zpiter)**zkappa
!
! BOUCLE DE NEWTON.
! NEWTON LOOP.
!
do jit=1,nbiter
    zew= es(ztiter)
    zcws=rcw+zdel*(rcs-rcw)
    zlhz=zlhzw+zdel*(zlhzi-zlhzw)
    zlh= folh (ztiter,zdel)
    zlstc=zlh/ztiter+zcws*rv/(zlh/ztiter)
    zrs=zrdsv*zew/(pp-zew)
    zf=zs2-rcpd*log(ztiter)+rd*log(pp-zew)-zrs*zlstc
    zdf=-rcpd/ztiter-zrs*((pp/(pp-zew))*zlstc*zlh/(rv &
&     *ztiter**2)+zcws*rv*zlhz/zlh**2+(rcpv-zcws) &
&     /ztiter)
    ztiter=ztiter-zf/zdf
enddo
!
! STOCKAGE DU RESULTAT.
! RESULT'S STORAGE.
!
wetpoint_arp=ztiter
end
function trho(pt,pqv,pqc)
! --------------------------------------------------------------
! **** *trho* Fonction température de densité: température virtuelle plus effets de flottabilité des condensats.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur:   2001-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
!   pt température en K.
!   pqv humidité spécifique de la vapeur d'eau (sans dimension).
!   pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie:
!   trho en K.
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM ,JPRB
USE const_ther, ONLY : RD
USE const_ther, ONLY : RV
implicit none
REAL(KIND=JPRB) :: PQV,pqc
REAL(KIND=JPRB) :: zrv,zrc
REAL(KIND=JPRB) :: PT,trho
!
!-------------------------------------------------
! Calcul des rapports de mélange.
!-------------------------------------------------
!
zrv=pqv/(1._JPRB-pqv-pqc)
zrc=pqc/(1._JPRB-pqv-pqc)
!
!-------------------------------------------------
! Expression de trho.
!-------------------------------------------------
!
trho=pt*(1._JPRB+zrv*rv/rd)/(1._JPRB+zrv+zrc)
end
