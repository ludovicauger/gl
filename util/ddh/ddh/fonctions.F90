MODULE constantes
! --------------------------------------------------------------
! **** Constantes physiques.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Auteur/author:   2001-01, J.M. Piriou d'après ARPEGE.
! Modifications:
! --------------------------------------------------------------
implicit none
save
!
!-------------------------------------------------
! Nombre d'itérations de la boucle de Newton.
!-------------------------------------------------
!
INTEGER(KIND=4), parameter :: nbiter=2
!      -----------------------------------------------------------------
!
!*       1.    DEFINE FUNDAMENTAL CONSTANTS.
!              -----------------------------
!
REAL(KIND=8), parameter :: rpi=3.14159265358979 ! pi.
REAL(KIND=8), parameter :: rclum=299792458. ! célérité de la lumière.
REAL(KIND=8), parameter :: rhpla=6.6260755e-34 ! cte de Planck.
REAL(KIND=8), parameter :: rkbol=1.380658e-23 ! cte de Bolzman.
REAL(KIND=8), parameter :: rnavo=6.0221367e+23 ! nombre d'Avogadro.
!
!     ------------------------------------------------------------------
!
!*       2.    DEFINE ASTRONOMICAL CONSTANTS.
!              ------------------------------
!
REAL(KIND=8), parameter :: rday=86400. ! jour solaire.
REAL(KIND=8), parameter :: rea=149597870000. ! demi-grand axe de rév. terrestre.
REAL(KIND=8), parameter :: rsiyea=365.25*rday*2.*rpi/6.283076 ! année sidérale.
REAL(KIND=8), parameter :: rsiday=rday/( 1. +rday/rsiyea) ! jour sidéral.
REAL(KIND=8), parameter :: romega=2.*rpi/rsiday ! vitesse angulaire terrestre.
!
! ------------------------------------------------------------------
!
! *       3.    DEFINE GEOIDE.
! --------------
!
REAL(KIND=8), parameter :: rg=9.80665 ! accélération de la pesanteur.
REAL(KIND=8), parameter :: ra=6371229. ! rayon terrestre.
!
! ------------------------------------------------------------------
!
! *       4.    DEFINE RADIATION CONSTANTS.
! ---------------------------
!
REAL(KIND=8), parameter :: rsigma=2. * rpi**5 * rkbol**4 /(15.* rclum**2 * rhpla**3) ! cte de Stefan-Bolzman.
!REAL(KIND=8), parameter :: rsigma=5.670509E-08
REAL(KIND=8), parameter :: ri0=1370. ! cte solaire.
!
! ------------------------------------------------------------------
!
! *       5.    DEFINE THERMODYNAMIC CONSTANTS, GAS PHASE.
! ------------------------------------------
!
REAL(KIND=8), parameter :: r=rnavo*rkbol ! cte des gaz parfaits.
REAL(KIND=8), parameter :: rmd=28.9644
REAL(KIND=8), parameter :: rmv=18.0153
REAL(KIND=8), parameter :: rmo3=47.9942
REAL(KIND=8), parameter :: rd=1000.*r/rmd ! cte spécifique de l'air sec.
REAL(KIND=8), parameter :: rv=1000.*r/rmv ! cte spécifique de la vapeur d'eau.
REAL(KIND=8), parameter :: rcpd=3.5*rd ! chaleur massique de l'air sec.
REAL(KIND=8), parameter :: rcvd=rcpd-rd
REAL(KIND=8), parameter :: rcpv=4. *rv ! chaleur massique de la vapeur d'eau.
REAL(KIND=8), parameter :: rcvv=rcpv-rv
REAL(KIND=8), parameter :: rkappa=rd/rcpd
REAL(KIND=8), parameter :: retv=rv/rd- 1. 
!
REAL(KIND=8), parameter :: ralpw =  .6022274788e+02
REAL(KIND=8), parameter :: rbetw =  .6822400210e+04
REAL(KIND=8), parameter :: rgamw =  .5139266694e+01
!
REAL(KIND=8), parameter :: ralps =  .3262117981e+02
REAL(KIND=8), parameter :: rbets =  .6295421339e+04
REAL(KIND=8), parameter :: rgams =  .5631331575e+00
!
REAL(KIND=8), parameter :: ralpd = -.2760156808e+02
REAL(KIND=8), parameter :: rbetd = -.5269788712e+03
REAL(KIND=8), parameter :: rgamd = -.4576133537e+01
! ------------------------------------------------------------------
!
! *       6.    DEFINE THERMODYNAMIC CONSTANTS, LIQUID PHASE.
! ---------------------------------------------
!
REAL(KIND=8), parameter :: rcw=4218. ! chaleur massique de l'eau liquide.
!
! ------------------------------------------------------------------
!
! *       7.    DEFINE THERMODYNAMIC CONSTANTS, SOLID PHASE.
! --------------------------------------------
!
REAL(KIND=8), parameter :: rcs=2106. ! chaleur massique de la glace.
!
! ------------------------------------------------------------------
!
! *       8.    DEFINE THERMODYNAMIC CONSTANTS, TRANSITION OF PHASE.
! ----------------------------------------------------
!
REAL(KIND=8), parameter :: rtt=273.16 ! point triple de l'eau.
REAL(KIND=8), parameter :: rdt=11.82
REAL(KIND=8), parameter :: rlvtt=2.5008e+6 ! chaleur latente eau vapeur > eau liquide.
REAL(KIND=8), parameter :: rlstt=2.8345e+6 ! chaleur latente eau vapeur > eau glace.
REAL(KIND=8), parameter :: rlvzer=rlvtt+rtt*(rcw-rcpv) ! chaleur latente de fusion à 0°K!
REAL(KIND=8), parameter :: rlszer=rlstt+rtt*(rcs-rcpv) ! chaleur latente de sublimation à 0°K!
REAL(KIND=8), parameter :: rlmlt=rlstt-rlvtt ! chaleur latente eau liquide > eau glace.
REAL(KIND=8), parameter :: ratm=100000. ! pression standard.
!
! ------------------------------------------------------------------
!
! *       9.    SATURATED VAPOUR PRESSURE.
! --------------------------
!
REAL(KIND=8), parameter :: restt=611.14
!
!-------------------------------------------------
! Constante de Joule.
!-------------------------------------------------
!
REAL(KIND=8), parameter :: rjoule=4.184

end
subroutine clouds(klev,pt,pqv,pp,cdcloud,cdsyntype)
! --------------------------------------------------------------
! **** *clouds* Diagnose type of clouds at each level, from a T, qv and p profile.
! --------------------------------------------------------------
! Subject:
! Method:
!	Ascents will be computed starting from each level of the input profile.
!	The parcel is raised from its level of origin LO to the level of condensation LC,
!	then to its level of free convection LFC (the parcel becomes buoyant),
!	then to the level of neutral buoyancy LNB, where the the parcel becomes unbuoyant.
!	All computations are done without any entrainment of environmental air.
! Externals:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! In input: 
! ----------
!	INTEGER: klev: number of levels.
!	REAL: pt: temperature (K).
!	REAL: pqv: specific humidity (no dim).
!	REAL: pp: pressure (Pa).
! WARNING: pressure values are supposed to icrease from pp(1) to pp(klev).
! In output:
! -----------
!	CHARACTER*2: cdcloud: cloud at each level:
!			Cl: clear
!			Ci: cirrus
!			St: stratus
!			Sc: stratocumulus
!			Cu: cumulus
!			Cb: cumulonimbus
!	CHARACTER*2: cdsyntype : maximum value of cdcloud in the vertical, the increasing order
!			being from Cl to Cb.
! --------------------------------------------------------------
!
use constantes, only: rg,rtt
implicit none
INTEGER(KIND=4) :: JLEV
REAL(KIND=8) :: zdepth
INTEGER(KIND=4) isyntype,jlev2
INTEGER(KIND=4) :: KLEV
REAL(KIND=8) pt(klev)
REAL(KIND=8) pqv(klev)
REAL(KIND=8) pp(klev)
character*2 cltypeloc
character*(*) cdcloud(klev)
character*(*) cdsyntype
REAL(KIND=8) zcin(klev)
REAL(KIND=8) zcape(klev)
INTEGER(KIND=4) ilc(klev)
INTEGER(KIND=4) ilfc(klev)
INTEGER(KIND=4) ilnb(klev)
INTEGER(KIND=4) icloud(klev)
REAL(KIND=8) zthetae_top(klev)
REAL(KIND=8) :: zPREC,theta
logical :: llverbose
REAL(KIND=8) :: zretained,zentr,zmc(klev)
!
!-------------------------------------------------
! Compute the parcel ascents.
!-------------------------------------------------
!
llverbose=.false.
zretained=0.
zentr=0.
call cin_cape(llverbose,klev,pt,pqv,pp,zretained,zentr,zcin,zcape,ilc,ilfc,ilnb,icloud,zmc,zthetae_top,zprec)
!
!-------------------------------------------------
! Compute a cloud type at each level.
!-------------------------------------------------
!
cdcloud=' '
isyntype=0
do jlev=klev,1,-1
	if(cdcloud(jlev) == ' ') then
		if(icloud(jlev) == 0) then
			!
			!-------------------------------------------------
			! No cloud.
			!-------------------------------------------------
			!
			cdcloud(jlev)='Cl'
		elseif(icloud(jlev) == 1) then
			!
			!-------------------------------------------------
			! Convective cloud.
			!-------------------------------------------------
			!
			if(ilnb(jlev) /= 0) then
				zdepth=pp(jlev)-pp(ilnb(jlev)) ! pressure depth of the cloud.
				if(zdepth > 40000.) then
					!
					!-------------------------------------------------
					! The cloud depth is greater than a given value: Cb.
					!-------------------------------------------------
					!
					cltypeloc='Cb'
					isyntype=max(isyntype,5)
					do jlev2=ilnb(jlev),jlev
						cdcloud(jlev2)=cltypeloc
					enddo
				else
					!
					!-------------------------------------------------
					! The cloud depth is smaller than a given value: Cu.
					!-------------------------------------------------
					!
					cltypeloc='Cu'
					isyntype=max(isyntype,4)
					cdcloud(jlev)=cltypeloc
				endif
			else
				!
				!-------------------------------------------------
				! No LNB could be computed. Shallow cloud.
				!-------------------------------------------------
				!
				cltypeloc='Cu'
				isyntype=max(isyntype,4)
				cdcloud(jlev)=cltypeloc
			endif
		elseif(icloud(jlev) == 2) then
			!
			!-------------------------------------------------
			! Non convective cloud. This cloud will be Ci, Sc or St.
			! If the local temperature is below 0°C, the cloud is a cirrus.
			! If the cloud is a warm one, theta is used:
			! if theta at the top of cloud is close enough to that
			! of the lowest level, the cloud is a Sc.
			!-------------------------------------------------
			!
			if(pt(jlev) < rtt) then
				cdcloud(jlev)='Ci'
				isyntype=max(isyntype,1)
			elseif(jlev == klev) then
				cdcloud(jlev)='St'
			else
				if(theta(pp(jlev),pt(jlev)) < theta(pp(klev),pt(klev)) + 1. &
				& .or. cdcloud(min(klev,jlev+1)) == 'Sc') then
					cdcloud(jlev)='Sc'
					isyntype=max(isyntype,3)
				else
					cdcloud(jlev)='St'
					isyntype=max(isyntype,2)
				endif
			endif
		else
			write(*,fmt=*) 'clouds/ERROR: type of cloud unexpected!...'
			write(*,fmt=*) icloud(jlev)
			stop 'call abort'
		endif
	endif
enddo
if(isyntype == 0) then
	cdsyntype='Cl'
elseif(isyntype == 1) then
	cdsyntype='Ci'
elseif(isyntype == 2) then
	cdsyntype='St'
elseif(isyntype == 3) then
	cdsyntype='Sc'
elseif(isyntype == 4) then
	cdsyntype='Cu'
elseif(isyntype == 5) then
	cdsyntype='Cb'
else
	write(*,fmt=*) 'clouds/ERROR: unexpected syn. type!...'
	write(*,fmt=*) isyntype
	stop 'call abort'
endif
end
subroutine cin_cape(ldverbose,klev,pt,pqv,pp,pretained,pentr,pcin,pcape,klc,klfc,klnb,kcloud,pmc,pthetae_top,pprec)
! --------------------------------------------------------------
! **** *cin_cape* Compute CIN, CAPE, and vertical location of clouds.
! --------------------------------------------------------------
! Subject:
! Method:
!	Ascents will be computed starting from each level of the input profile.
!	The parcel is raised from its level of origin LO to the level of condensation LC,
!	then to its level of free convection LFC (the parcel becomes buoyant),
!	then to the level of neutral buoyancy LNB, where the the parcel becomes unbuoyant.
!	All computations are done without any entrainment of environmental air.
! Externals:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! In input: 
! ----------
!	INTEGER: klev: number of levels.
!	REAL: pt: temperature (K).
!	REAL: pqv: specific humidity (no dim).
!	REAL: pp: pressure (Pa).
! WARNING: pressure values are supposed to icrease from pp(1) to pp(klev).
!	REAL(KIND=8) pretained: fraction of the condensates which is retained, i.e. which does not precipitate.
!       if pretained=1. ==> reversible moist ascent.
!                      it is assumed that all the parcel's condensed
!                      water is retained, thus liquid and ice sustents reduce the buoyancy.
!        if pretained=0. ==> "irreversible" (pseudo-adiabatic) moist ascent.
!                       liquid and ice sustents precipitate
!                       instantaneously and thus do not affect the buoyancy.
!       pretained can be used with values between 0. and 1..
!	REAL(KIND=8) pentr: vertical entrainement coefficient 
!	     (in Pa**-1, useful range: between 0. (no entrainment) and 1.E-04 Pa**-1).
!
! In output:
! -----------
!	REAL: pcin (J/kg): CIN, Convection INhibition,
!	       massic energy to raise the parcel from 
!	       LO to LC then to LFC (see above).
!	       Only negative terms are cumulated.
!	REAL: pcape (J/kg): CAPE, Convection Available Potential Energy,
!	       massic energy  provided by the raise of the parcel
!	       from LFC to LNB (see above).
!	       Only positive terms are cumulated.
!	INTEGER: klc(jlev) LC of the parcel raised from jlev.
!	INTEGER: klfc(jlev) LFC of the parcel raised from jlev.
!	INTEGER: klnb(jlev) LNB of the parcel raised from jlev.
!	INTEGER: kcloud: 1 if convective cloud at this level,
!	        2 if "close to saturation" cloud at this level,
!	        0 if no cloud at this level.
!	        If both convective and "near saturation" are present, the output is 1.
!	REAL: pmc (kg/m2/s): convective mass flux profile, for a parcel starting from the lowest level.
!	REAL: pthetae_top (K): array receiving the potential temperature of the parcel raised up to the LNB.
!	REAL: pprec (kg/m2): precipitations cumulated over all ascents.
! --------------------------------------------------------------
!
use constantes, only: rg,rtt
implicit none

INTEGER(KIND=4) :: IPOS
INTEGER(KIND=4) :: JLEV
INTEGER(KIND=4) :: JLEV1
INTEGER(KIND=4) :: KLEV
INTEGER(KIND=4) :: kcloud(klev)
INTEGER(KIND=4) :: klc(klev)
INTEGER(KIND=4) :: klfc(klev)
INTEGER(KIND=4) :: klnb(klev)
INTEGER(KIND=4) :: ilevx

LOGICAL :: ldverbose
LOGICAL :: LLSAT
LOGICAL :: LLbuoy
LOGICAL :: LLopt

REAL(KIND=8) :: PPREC
REAL(KIND=8) :: ZDLOG
REAL(KIND=8) :: ZPREC
REAL(KIND=8) :: ZPRESS
REAL(KIND=8) :: ZQS
REAL(KIND=8) :: ZQV
REAL(KIND=8) :: ZQV1,ZQV2
REAL(KIND=8) :: ZRT
REAL(KIND=8) :: ZT,pretained,zadd
REAL(KIND=8) :: ZT1,ZT2,zql,zqi,zqc,tv,thetav,thetavl,thetal,tvl
REAL(KIND=8) :: Zbuoy
REAL(KIND=8) :: Zbuoy_PREC
REAL(KIND=8) :: pcape(klev)
REAL(KIND=8) :: zcape(klev)
REAL(KIND=8) :: pcin(klev)
REAL(KIND=8) :: pp(klev)
REAL(KIND=8) :: pqv(klev)
REAL(KIND=8) :: pt(klev)
REAL(KIND=8) :: pthetae_top(klev)
REAL(KIND=8) :: pentr,pmc(klev)
REAL(KIND=8) :: qs,r_hum,t_evol_ad_hum,theta,t_evol_ad_seche
REAL(KIND=8) :: zcapex
!
!-------------------------------------------------
! Default initializations.
!-------------------------------------------------
!
!
!-------------------------------------------------
! Option to continue the parcel ascent.
!-------------------------------------------------
!
llopt=.false. ! true if ascent=(buoyancy OR cum. CAPE > 0), false if ascent=(buoyancy).
!
!-------------------------------------------------
! Initialize to zero.
!-------------------------------------------------
!
!
!-------------------------------------------------
! pcin: CIN: <= 0.: vertical integral from surf. to current level 
!            of the buoyancy force, where <= 0.
!-------------------------------------------------
!
pcin= 0.  
!
!-------------------------------------------------
! pcape: CAPE: >= 0.: vertical integral from surf. to current level 
!            of the buoyancy force, where >= 0.
!-------------------------------------------------
!
pcape= 0. 
!
!-------------------------------------------------
! zcape: vertical integral from surf. to current level 
!        of the buoyancy force, everywhere!
!-------------------------------------------------
!
zcape= 0. 
!
!-------------------------------------------------
! Mass flux.
!-------------------------------------------------
!
pmc= 0. 
!
!-------------------------------------------------
! Integer levels.
!-------------------------------------------------
!
klc=0
klfc=0
klnb=0
kcloud=0
pthetae_top= 0. 
pprec= 0. 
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
	!	0 if parcel between LO and LC.
	!	1 if parcel between LC and LFC.
	!	2 if parcel between LFC and LNB.
	!	3 if parcel between LNB and top of profile.
	!-------------------------------------------------
	!
	ipos=0 
	!
	!-------------------------------------------------
	! Diagnostic: kcloud=2 if close to saturation.
	!-------------------------------------------------
	!
	if(pqv(jlev1)/qs(pt(jlev1),pp(jlev1)) > 0.9) then
		!
		!-------------------------------------------------
		! "Near saturation" cloud.
		!-------------------------------------------------
		!
		kcloud(jlev1)=2
	endif
	!
	!-------------------------------------------------
	! For each LO, one will raise the parcel up to the top.
	!-------------------------------------------------
	!
	zt=pt(jlev1)
	zqv=pqv(jlev1)
	zprec= 0. 
	zql= 0. 
	zqi= 0. 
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
		! Note that zqc is zql+zqi and thus will be 0. if pretained=0.,
		! i.e. if liquid and ice sustents are supposed to precipitate instantaneously.
		!-------------------------------------------------
		!
		zqc=zql+zqi
		zbuoy=(tvl(zt,zqv,zqc)/tv(pt(jlev),pqv(jlev))- 1. )*r_hum(pqv(jlev))*pt(jlev)
		if(llopt) then
			llbuoy=zbuoy >=  0.  .or. zcape(jlev1) > 0. ! true if ascending parcel.
		else
			llbuoy=zbuoy >=  0.  ! true if buoyant parcel.
		endif
		!
		!-------------------------------------------------
		! CIN and CAPE integrals.
		!-------------------------------------------------
		!
		if(jlev < jlev1) then
			zdlog=log(pp(jlev+1)/pp(jlev))
			zrt= 0.5 *(zbuoy+zbuoy_prec)*zdlog
			!zrt= 0.5 *(zbuoy+zbuoy_prec)*(pp(jlev+1)-pp(jlev))/( 0.5 *(pp(jlev)+pp(jlev+1)))
			if(zrt >  0. ) then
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
			zcape(jlev1)=zcape(jlev1)+zrt
		endif
		zbuoy_prec=zbuoy
		if(jlev1 == klev) then
			!
			!-------------------------------------------------
			! Mass flux profile.
			!-------------------------------------------------
			!
			pmc(jlev)=pp(jlev)/r_hum(pqv(jlev))/pt(jlev)*sqrt(max( 0. , 2. *zcape(jlev1))) ! kg/m2/s.
		endif
		if(ldverbose .and. jlev1 == klev) then
			!
			!-------------------------------------------------
			! Saturation and CAPE profiles.
			!-------------------------------------------------
			!
			write(77,fmt='(2i3,5(a,g9.3),a,i3,2(a,l3),3(a,g9.3))') &
			& jlev1,jlev,' qvn=',zqv,' qsn=',zqs,' thetan=',theta(pp(jlev),zt)-rtt &
			& ,' theta=',theta(pp(jlev),pt(jlev))-rtt,' pp=',pp(jlev)/100. &
			&,' ipos=',ipos,' sat=',llsat,' buoy=',llbuoy &
			&,' pcin=',pcin(jlev1),' pcape=',pcape(jlev1) &
			&,' psum=',zcape(jlev1)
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
			write(79,fmt='(9g12.5)') theta(pp(jlev),zt),-pp(jlev)/100.
			write(80,fmt='(9g12.5)') thetav(pp(jlev),zt,zqv),-pp(jlev)/100.
			write(81,fmt='(9g12.5)') thetal(pp(jlev),zt,zqv,zqc),-pp(jlev)/100.
			write(82,fmt='(9g12.5)') thetavl(pp(jlev),zt,zqv,zqc),-pp(jlev)/100.
			!
			!-------------------------------------------------
			! qv and qc=ql+qi profiles.
			!-------------------------------------------------
			!
			write(83,fmt='(9g12.5)') zqv,-pp(jlev)/100.
			write(84,fmt='(9g12.5)') zqc,-pp(jlev)/100.
			write(85,fmt='(9g12.5)') pmc(jlev),-pp(jlev)/100.
			!
			!-------------------------------------------------
			! Buoyancy profile in K.
			!-------------------------------------------------
			!
			write(86,fmt='(9g12.5)') zt-pt(jlev),-pp(jlev)/100.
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
				elseif(ipos == 3) then
				else
					print*,'cin_cape/ERROR: unexpected ipos!...',ipos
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
					!exit
				elseif(ipos == 3) then
				else
					print*,'cin_cape/ERROR: unexpected ipos!...',ipos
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
				elseif(ipos == 3) then
				else
					print*,'cin_cape/ERROR: unexpected ipos!...',ipos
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
					!exit
				elseif(ipos == 3) then
				else
					print*,'cin_cape/ERROR: unexpected ipos!...'
					stop 'call abort'
				endif
			endif
		endif
		if(llsat) then
			!
			!-------------------------------------------------
			! If the parcel is oversaturated, this oversaturation is removed.
			! This is done through an isobaric transformation from (zt,zqv) to (zt1,zqv1).
			!-------------------------------------------------
			!
			call evol_ad_hum_isobare(zt,zqv,pp(jlev),zt1,zqv1)
			zadd=pretained*(zqv-zqv1)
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
				zadd=pretained*(zqv1-zqv2)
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
			zprec=zprec+max( 0. ,(zqv-zqv2))*(pp(jlev)-pp(jlev-1))/rg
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
		!
		!-------------------------------------------------
		! Entrainement: relax towards the environment.
		!-------------------------------------------------
		!
		if(zt > pt(jlev-1)) then
			zt=max(pt(jlev-1),zt+pentr*(pp(jlev)-pp(jlev-1))*(pt(jlev-1)-zt))
		else
			zt=min(pt(jlev-1),zt+pentr*(pp(jlev)-pp(jlev-1))*(pt(jlev-1)-zt))
		endif
		if(zqv > pqv(jlev-1)) then
			zqv=max(pqv(jlev-1),zqv+pentr*(pp(jlev)-pp(jlev-1))*(pqv(jlev-1)-zqv))
		else
			zqv=min(pqv(jlev-1),zqv+pentr*(pp(jlev)-pp(jlev-1))*(pqv(jlev-1)-zqv))
		endif
	enddo
	if(ldverbose .and. jlev1 == klev) print*,'Final ql=',zql,', final qi=',zqi
	!
	!-------------------------------------------------
	! If CAPE is 0, CIN is put also to 0, in order
	! not to saturate the graphics with very negative CINs
	! where no convection is to be expected anyway.
	!-------------------------------------------------
	!
	!if(pcape(jlev1) ==  0. ) pcin(jlev1) =  0. 
	!
	!-------------------------------------------------
	! If some CAPE is present, and CIN is not too large, all levels from LC to LNB are cloudy ones.
	!-------------------------------------------------
	!
	if(pcape(jlev1) > 0. .and. abs(pcin(jlev1)) < 100.) then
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
			if(ldverbose) print*,'Parcel raised from level ',jlev1,': LNB at ',klnb(jlev1),', LC at ',klc(jlev1)
			if(ldverbose) print*,'CIN (jlev1=',jlev1,')=',pcin(jlev1)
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
!
!-------------------------------------------------
! Compute convective levels and write in kcloud:
! Firstly, diagnose which initial level has the highest (CIN+CAPE).
! Secondly, put kcloud=1 from LC to LNB of this ascent.
!-------------------------------------------------
!
!
!-------------------------------------------------
! Diagnose which initial level has the highest (CIN+CAPE).
!-------------------------------------------------
!
zcapex=0.
ilevx=0
do jlev=1,klev
	if(pcape(jlev)+pcin(jlev) > zcapex) then
		zcapex=pcape(jlev)+pcin(jlev)
		ilevx=jlev
	endif
enddo
!
!-------------------------------------------------
! Put kcloud=1 from LC to LNB of this ascent.
!-------------------------------------------------
!
if(ilevx /= 0) then
	do jlev=klc(ilevx),klnb(ilevx),-1
		kcloud(jlev)=1
	enddo
endif
end
function hcla(klev,pthetav,pz)
! --------------------------------------------------------------
! **** *hcla* Hauteur de la couche limite atmosphérique.
! --------------------------------------------------------------
! Subject:
!
! Explicit arguments:
!
! Implicit arguments:
!
! Method:
!	Inspirée de Ayotte 1996, Bound. Layer Meteor., vol 79, 131-175, equ (9) page 141.
!	Afin de rendre le diagnostic plus robuste aux couches minces
!	cette équation a été intégrée sur la verticale, avec fluctuations linéaires
!	de couche à couche, cf doc. interne Piriou et Geleyn 2002 
!	"Diagnostics de hauteur de couche limite".
!
! Externals:
!
! Auteur/author:   2002-03, J.M. Piriou.
!
! Modifications:
! --------------------------------------------------------------
! Input:
!	klev: nombre de niveaux du profil de thetav.
!	pthetav: profil vertical de thetav (K).
!	pz: profil vertical de l'élévation (m).
!	    ATTENTION: pz doit croître de klev à 1.
!      pz doit être une élévation au dessus de la surface,
!      i.e. ne doit pas être une altitude. pz(klev) peut être
!      nul ou non, i.e. les tableaux d'entrée 
!      peuvent contenir ou non la surface.
! Output:
!	hcla: hauteur de la couche limite atmosphérique (m).
! --------------------------------------------------------------
!
!-------------------------------------------------
! Types implicites.
!-------------------------------------------------
!
implicit none
INTEGER(KIND=4) klev,jlev
REAL(KIND=8) pthetav(klev), pz(klev)
REAL(KIND=8) zthetav(klev+1), zz(klev+1)
REAL(KIND=8) hcla,zkhi0,zkhi1,zint,zthetav_prime(klev+1),zeps
REAL(KIND=8) zbig,zdelta,zarg1,zarg2,zpsi,zthetav_prime_2,zbin
INTEGER(KIND=4) ilev
LOGICAL lldebug
!
!-------------------------------------------------
! Si les tableaux d'entrée ne contiennent pas la surface, on l'y ajoute.
!-------------------------------------------------
!
if(pz(klev) /=  0. ) then
	!
	!-------------------------------------------------
	! Il faut ajouter la surface.
	!-------------------------------------------------
	!
	ilev=klev+1
	do jlev=1,klev
		zz(jlev)=pz(jlev)
		zthetav(jlev)=pthetav(jlev)
	enddo
	zz(klev+1)= 0. 
	zthetav(klev+1)=pthetav(klev)
else
	!
	!-------------------------------------------------
	! La surface est déjà présente. Rien à ajouter.
	!-------------------------------------------------
	!
	ilev=klev
	do jlev=1,klev
		zz(jlev)=pz(jlev)
		zthetav(jlev)=pthetav(jlev)
	enddo
endif
zkhi0=0.25
zkhi1=zkhi0/4.
zeps=0.001
zbig=30.
!
!-------------------------------------------------
! Intégrale ascendante.
!-------------------------------------------------
!
hcla= 0. 
zint= 0. 
zthetav_prime(ilev)= 0. 
lldebug=.false.
if(lldebug) then
	write(*,fmt=*) '  niveau       |   z           |  thetav       |    zpsi       |   zdelta      |   zarg2       |   hcla        |               |'
endif
do jlev=ilev-1,1,-1
	!
	!-------------------------------------------------
	! Intégrale de thetav.
	!-------------------------------------------------
	!
	zint=zint+(zz(jlev)-zz(jlev+1))* 0.5 *(zthetav(jlev)+zthetav(jlev+1))
	!
	!-------------------------------------------------
	! thetav': différence entre thetav du niveau courant 
	! et la moyenne de thetav entre la surface et le niveau courant.
	!-------------------------------------------------
	!
	zthetav_prime(jlev)=zthetav(jlev)-zint/zz(jlev)
	!
	!-------------------------------------------------
	! Ecart de thetav' du niveau précédent au courant.
	!-------------------------------------------------
	!
	zdelta=zthetav_prime(jlev)-zthetav_prime(jlev+1)
	!
	!-------------------------------------------------
	! Sécurité en division: zdelta va servir au dénominateur.
	! On le borne pour éviter la division par zéro, en conservant son signe.
	!-------------------------------------------------
	!
	zbin=max( 0. ,sign( 1. ,abs(zdelta)-zeps))
	zdelta=zbin*zdelta+( 1. -zbin)*zeps*sign( 1. ,zdelta)
	zthetav_prime_2=zthetav_prime(jlev+1)+zdelta
	!
	!-------------------------------------------------
	! Sécurité en débordement de l'exponentielle: on utilise
	! la fonction log(cosh) pour les arguments inférieurs à zbig,
	! et son asymptote au-delà.
	!-------------------------------------------------
	!
	zarg2=(zthetav_prime_2-zkhi0)/zkhi1
	zarg1=(zthetav_prime(jlev+1)-zkhi0)/zkhi1
	zpsi= 0.5 *( 1. -zkhi1/zdelta &
	& *(max(log(cosh(min(abs(zarg2),zbig))),abs(zarg2)-log( 2. )) &
	& -max(log(cosh(min(abs(zarg1),zbig))),abs(zarg1)-log( 2. ))))
	!
	!-------------------------------------------------
	! Intégrale de dz, avec pour poids zpsi.
	!-------------------------------------------------
	!
	hcla=hcla+(zz(jlev)-zz(jlev+1))*zpsi
	!
	!-------------------------------------------------
	! Impressions.
	!-------------------------------------------------
	!
	if(lldebug) write(*,fmt='(i16,9g12.5)') jlev,zz(jlev),zthetav(jlev),zpsi,zdelta,zarg2,hcla
enddo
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
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RCW
USE CONSTANTES, ONLY : RCS
implicit none 
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PQL
REAL(KIND=8) :: pqi
REAL(KIND=8) cp
cp=rcpd*( 1. -pqv-pql-pqi)+rcpv*pqv+rcw*pql+rcs*pqi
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
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RV

implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQ
REAL(KIND=8) e
e=pp*pq/(( 1. -pq)*rd/rv+pq)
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
USE CONSTANTES, ONLY : RALPD
USE CONSTANTES, ONLY : RALPW
USE CONSTANTES, ONLY : RBETD
USE CONSTANTES, ONLY : RBETW
USE CONSTANTES, ONLY : RGAMD
USE CONSTANTES, ONLY : RGAMW
USE CONSTANTES, ONLY : RTT
implicit none
REAL(KIND=8) :: PT
REAL(KIND=8) es
es=exp( &
& (ralpw+ralpd*max( 0. ,sign( 1. ,rtt-pt))) &
& -(rbetw+rbetd*max( 0. ,sign( 1. ,rtt-pt)))/pt &
& -(rgamw+rgamd*max( 0. ,sign( 1. ,rtt-pt)))*log(pt))
if(es == 0.) then
	!
	!-------------------------------------------------
	! Cas d'underflow.
	!-------------------------------------------------
	!
	write(*,fmt=*) 'es/ATTENTION: underflow!... pt=',pt
	write(*,fmt=*) 
endif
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
USE CONSTANTES, ONLY : RALPS
USE CONSTANTES, ONLY : RBETS
USE CONSTANTES, ONLY : RGAMS
implicit none
REAL(KIND=8) :: PT
REAL(KIND=8) ess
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
USE CONSTANTES, ONLY : RALPW
USE CONSTANTES, ONLY : RBETW
USE CONSTANTES, ONLY : RGAMW
implicit none
REAL(KIND=8) :: PT,esw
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
!	On résout en T 
!	     f(T)=cp*(T-T0)+L*(q-q0)=0
!	avec la contrainte q=qs(T,p0),
!	On résout par la méthode de Newton, en itérant
!	T --> T-f(T)/f'(T), avec pour point de départ T0.
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pt0: température de départ (K).
!	pqv0: humidité spécifique de départ (kg/kg).
!	pp0: pression de départ et d'arrivée (Pa).
! En sortie:
!	pt: température d'arrivée (K).
!	pqv: humidité spécifique d'arrivée (kg/kg).
!	     Elle est égale à qs(pt,pp0).
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RTT
implicit none
INTEGER(KIND=4) :: JIT
REAL(KIND=8) :: PP0
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PQV0
REAL(KIND=8) :: PT
REAL(KIND=8) :: PT0
REAL(KIND=8) :: ZCP
REAL(KIND=8) :: zglace
REAL(KIND=8) :: ZL
REAL(KIND=8) :: ZQI
REAL(KIND=8) :: ZQL
REAL(KIND=8) :: ZT_DEPART,qs,folh,cp,fderqs,fderfolh

pt=pt0
pqv=qs(pt,pp0)
zql= 0. 
zqi= 0. 
do jit=1,10
	zt_depart=pt
	!
	!-------------------------------------------------
	! Chaleur latente.
	!-------------------------------------------------
	!
	zglace=max( 0. ,sign( 1. ,rtt-pt))
	zl=folh(pt,zglace)
	!
	!-------------------------------------------------
	! Itération de Newton.
	!-------------------------------------------------
	!
	zcp=cp(pqv,zql,zqi)
	pt=pt-(zcp*(pt-pt0)+zl*(pqv-pqv0)) &
	& /(zcp+(rcpv-rcpd+zl)*fderqs(pt,pp0)+pqv*fderfolh(zglace))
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
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RETV
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) :: ZES
REAL(KIND=8) :: ZRAPP,fderqs,es,fodles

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
USE CONSTANTES, ONLY : RBETD
USE CONSTANTES, ONLY : RBETW
USE CONSTANTES, ONLY : RGAMD
USE CONSTANTES, ONLY : RGAMW
USE CONSTANTES, ONLY : RTT
implicit none
REAL(KIND=8) :: PT
REAL(KIND=8) :: zglace,fodles

!
! FONCTION DERIVEE DU LOGARITHME NEPERIEN DE LA PRECEDENTE (FOEW) .
! INPUT : pt = TEMPERATURE
! PDELARG = 0 SI EAU (QUELQUE SOIT pt)
! 1 SI GLACE (QUELQUE SOIT pt).
zglace=max( 0. ,sign( 1. ,rtt-pt))
fodles = ( &
& ( rbetw+zglace*rbetd ) &
& - ( rgamw+zglace*rgamd ) * pt ) &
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
USE CONSTANTES, ONLY : RBETD
USE CONSTANTES, ONLY : RBETW
USE CONSTANTES, ONLY : RGAMD
USE CONSTANTES, ONLY : RGAMW
USE CONSTANTES, ONLY : RV
USE CONSTANTES, ONLY : RTT
implicit none
REAL(KIND=8) :: PDELARG
REAL(KIND=8) :: PT
REAL(KIND=8) folh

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
USE CONSTANTES, ONLY : RGAMD
USE CONSTANTES, ONLY : RGAMW
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PDELARG
REAL(KIND=8) fderfolh

fderfolh=-rv*(rgamw+pdelarg*rgamd) ! L complet (eau liquide/glace).
!fderfolh=-0.00237e6 ! L Bolton (i.e. L vapeur/eau liquide).
!fderfolh= 0.  ! L constant.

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
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	hr (sans dimension).
! --------------------------------------------------------------
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PT,hr,e,es

hr=e(max( 0. ,pqv),pp)/es(pt)
end
subroutine point_condens(pt0,pqv0,pp0,ptcond,ppcond)
! --------------------------------------------------------------
! **** *point_condens* Calcul du point de condensation d'une particule donnée par (T0, qv0, p0).
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
!	On résout en p
!	     qs(T,p)=qv0
!	     avec T=T0*(p0/p)**(R/cp)
!	On résout par la méthode de Newton, en itérant
!	p --> p-f(p)/f'(p), avec pour point de départ p0.
! Externes:
! Auteur/author:   2000-10, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pt0: température de départ (K).
!	pqv0: humidité spécifique de départ (Pa).
!	pp0: pression de départ (Pa).
! En sortie:
!	ptcond température du point de condensation (K).
!	ppcond pression du point de condensation (Pa).
! --------------------------------------------------------------
implicit none
INTEGER(KIND=4) :: JIT
REAL(KIND=8) :: PP0
REAL(KIND=8) :: PPCOND
REAL(KIND=8) :: PQV0
REAL(KIND=8) :: PT0
REAL(KIND=8) :: PTCOND
REAL(KIND=8) :: ZDERI,zpcond2
REAL(KIND=8) :: ZDP
REAL(KIND=8) :: ZFONC
REAL(KIND=8) :: ZPPREC
REAL(KIND=8) :: ZQV
REAL(KIND=8) :: ZTPLUS,qs,t_evol_ad_seche

ptcond=pt0
ppcond=pp0
zdp=5.
zqv= 0. 
do jit=1,10
	zpprec=ppcond
	zfonc=qs(ptcond,ppcond) ! valeur en p.
	ztplus=t_evol_ad_seche(ptcond,zqv,ppcond,ppcond+zdp) ! T(p+dp).
	zderi=(qs(ztplus,ppcond+zdp)-zfonc)/zdp ! dérivée [qs(T(p+dp),p+dp)-qs(T,p)]/dp.
	zpcond2=ppcond-(zfonc-pqv0)/zderi
	if(zpcond2 > 0.) then
		!
		!-------------------------------------------------
		! L'algorithme fournit une valeur de pression plausible.
		! On la prend pour ébauche de Newton suivante.
		! Dans les autres cas on laisse la valeur de pression stationner.
		!-------------------------------------------------
		!
		ppcond=zpcond2
	endif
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
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) :: ZES,qs,es,qv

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
! Auteur/author:   2003-07, J.M. Piriou, d'après ARPEGE.
! Modifications:
! --------------------------------------------------------------
! En entree: pe tension de vapeur en Pa.
! pp pression en Pa.
! En sortie: q (sans dimension).
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RETV
implicit none
REAL(KIND=8) :: PE
REAL(KIND=8) :: PP,qv,zesp

zesp=pe/pp
qv = zesp / (  1. +RETV*MAX( 0. ,( 1. -zesp)) )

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
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PQV,r_hum

r_hum=rd+(rv-rd)*pqv
end
function delta_h_ad_hum(pp,pt,pp0,pt0,pglace,plog)
! --------------------------------------------------------------
! **** *delta_h_ad_hum* Calcul de la fonction delat(h) dont on cherche le zéro
! pour calculer les évolutions pseudo-adiabatiques humides.
! Appelé par t_evol_ad_hum.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2003-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pt: température (K).
!	pglace: 1 si phase glace, 0 si phase liquide.
!	plog: constante à soustraire.
! En sortie:
!	delta(h) (J/kg).
! --------------------------------------------------------------
implicit none
REAL(KIND=8) :: pp,pt,pp0,pt0,pglace,plog
REAL(KIND=8) :: delta_h_ad_hum,qs,r_hum,zqv,zl,zcp,zrdlog,folh,zql,zqi,cp,zqv0
!
!-------------------------------------------------
! Humidité saturante.
!-------------------------------------------------
!
zqv=qs(pt,pp)
zqv0=qs(pt0,pp0)
!
!-------------------------------------------------
! Chaleur latente.
!-------------------------------------------------
!
! Calcul où l'on considère que toute la chaleur latente libérée
! est récupérée par la vapeur d'eau pour se réchauffer.
!
zl=folh(pt,pglace)
!
! Calcul où l'on considère qu'une part seulement de la chaleur latente libérée
! est récupérée par la vapeur d'eau pour se réchauffer:
! le reste reste dans l'eau liquide ou glace.
! Ce calcul fournit des CAPE plus réalistes,
! mais n'est pas conservatif d'une énergie totale
! qui ne prendrait pas en compte l'énergie interne des particules
! d'eau et de glace.
!
!zratio=0.92 ; zl=zratio*folh(pt,pglace) ; zl0=zratio*folh(pt0,pglace)
!
!
!-------------------------------------------------
! Cp et dlog.
!-------------------------------------------------
!
zql=0.
zqi=0.
zcp=cp(zqv,zql,zqi)
zrdlog=r_hum(zqv)*plog
delta_h_ad_hum=zcp*(pt-pt0)+zl*(zqv-zqv0)-pt*zrdlog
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
!	pt0: température de départ (K).
!	pqv0: humidité spécifique de départ (et d'arrivée, puisqu'aucune condensation ici) (kg/kg).
!	      l'humidité spécifique sert simplement à calculer R et cp.
!	pp0: pression de départ (Pa).
!	pp: pression d'arrivée (Pa).
! En sortie:
!	t_evol_ad_seche: température d'arrivée (K).
! --------------------------------------------------------------
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PP0
REAL(KIND=8) :: PQV0
REAL(KIND=8) :: PT0
REAL(KIND=8) :: ZQI
REAL(KIND=8) :: ZQL,t_evol_ad_seche,r_hum,cp

zql= 0. 
zqi= 0. 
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
implicit none
INTEGER(KIND=4) :: JIT
REAL(KIND=8) :: PE
REAL(KIND=8) :: ZDERI
REAL(KIND=8) :: ZDT
REAL(KIND=8) :: ZES
REAL(KIND=8) :: ZT
REAL(KIND=8) :: ZTPREC,es,td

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
!	On ramène une particule donnée par (p,T) au niveau standard via une adiabatique sèche.
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   98-01, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pt température en K.
!	pp pression en Pa.
! En sortie: 
!	theta en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) theta

theta=pt*(ratm/pp)**(rd/rcpd)
end
function thetap(pp,pt)
! --------------------------------------------------------------
! **** *thetap* Fonction theta': température potentielle pseudo-adiabatique.
! --------------------------------------------------------------
! Sujet:
!	On ramène une particule donnée par (p,T) au niveau standard via une pseudo-adiabatique humide.
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2003-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pt température en K.
!	pp pression en Pa.
! En sortie: 
!	thetap en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) thetap,t_evol_ad_hum

!
!-------------------------------------------------
! On va du point courant au niveau p standard
! via une theta'w (évolution adiabatique humide irréversible).
!-------------------------------------------------
!
thetap=t_evol_ad_hum(pt,pp,ratm)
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
!	ptheta potential temperature in K.
!	pp pressure in Pa.
! En sortie: 
!	t in K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PTHETA
REAL(KIND=8) t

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
!	pp pression en Pa.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	thetad en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQV,thetad,e,td

thetad=td(e(pqv,pp))*(ratm/pp)**(rd/rcpd)
end
function thetaw(pp,pt,pqv)
! --------------------------------------------------------------
! **** *thetaw* Température du thermomètre mouillé ramenée adiabatiquement au niveau standard.
! ATTENTION: il ne faut pas la confondre avec la theta'w, qui est elle ramenée au niveau
! standard via une pseudo-adiabatique humide.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur/author:   2003-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	thetaw en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
implicit none
REAL(KIND=8) :: pp,pt,pqv
REAL(KIND=8) :: thetaw,tw

thetaw=tw(pp,pt,pqv)*(ratm/pp)**(rd/rcpd)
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
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	thetae en K.
! --------------------------------------------------------------
implicit none
INTEGER(KIND=4) :: IETAPES
INTEGER(KIND=4) :: JETAPES
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PT
REAL(KIND=8) :: ZDELTAP
REAL(KIND=8) :: ZP
REAL(KIND=8) :: ZPLIM
REAL(KIND=8) :: ZPPREC
REAL(KIND=8) :: ZQV
REAL(KIND=8) :: ZQV1
REAL(KIND=8) :: ZQVPREC
REAL(KIND=8) :: ZT
REAL(KIND=8) :: ZT1
REAL(KIND=8) :: ZTPREC,thetae,qs,t_evol_ad_hum,t_evol_ad_seche,theta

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
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	thetae_bolton en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PT
REAL(KIND=8) :: ZE
REAL(KIND=8) :: ZR
REAL(KIND=8) :: ZTCOND,thetae_bolton,e

ze=e(max( 0. ,pqv),pp)
zr=pqv/( 1. -pqv)*1000. ! r en g/kg.
if(ze /=  0. ) then
	ztcond=2840./(3.5*log(pt)-log(ze/100.)-4.805)+55. ! equ. (21) de Bolton 1980.
	!zhr=ze/es(pt) ; ztcond= 1. /( 1. /(pt-55.)-log(zhr)/2840.)+55. ! equ. (22) de Bolton 1980.
else
	ztcond=pt
endif
thetae_bolton=pt*(ratm/pp)**(0.2854*( 1. -0.28E-3*zr)) &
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
!	pp pression en Pa.
!	pt température en K.
! En sortie: 
!	thetaes en K.
! --------------------------------------------------------------
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) :: thetaes,thetae,qs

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
!	pp pression en Pa.
!	pt température en K.
! En sortie: 
!	thetaes_bolton en K.
! --------------------------------------------------------------
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT,thetae_bolton,qs,thetaes_bolton
thetaes_bolton=thetae_bolton(pp,pt,qs(pt,pp))
end
function thetapw(pp,pt,pqv)
! --------------------------------------------------------------
! **** *thetapw* Fonction theta'w.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode: 
! Externes:
! Auteur/author:   2002-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique (kg/kg).
! En sortie: 
!	thetapw en K.
! --------------------------------------------------------------
use constantes, only: ratm
implicit none
REAL(KIND=8) :: pp,pt,pqv,thetapw,zt_cond,zp_cond,t_evol_ad_hum
!
!-------------------------------------------------
! On recherche le point de condensation issu du point courant.
!-------------------------------------------------
!
call point_condens(pt,pqv,pp,zt_cond,zp_cond)
!
!-------------------------------------------------
! On va du point de condensation au niveau p standard
! via une theta'w (évolution adiabatique humide irréversible).
!-------------------------------------------------
!
thetapw=t_evol_ad_hum(zt_cond,zp_cond,ratm)
end
function thetapw_arp(pp,pt,pqv,pql,pqi)
! --------------------------------------------------------------
! **** *thetapw_arp* theta'w.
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
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RCS
USE CONSTANTES, ONLY : RCW
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RESTT
USE CONSTANTES, ONLY : RKAPPA
USE CONSTANTES, ONLY : RTT
USE CONSTANTES, ONLY : RV, NBITER
implicit none
INTEGER(KIND=4) :: JIT
REAL(KIND=8) :: ZCPLNTT
REAL(KIND=8) :: ZCWS
REAL(KIND=8) :: ZDELTA
REAL(KIND=8) :: ZDF
REAL(KIND=8) :: ZDLEW
REAL(KIND=8) :: ZDLSTT
REAL(KIND=8) :: ZE
REAL(KIND=8) :: ZEPSP
REAL(KIND=8) :: ZEPSRH
REAL(KIND=8) :: ZEW
REAL(KIND=8) :: ZF
REAL(KIND=8) :: ZKAPPA
REAL(KIND=8) :: ZKDI
REAL(KIND=8) :: ZKDW
REAL(KIND=8) :: ZKNI
REAL(KIND=8) :: ZKNW
REAL(KIND=8) :: ZLH
REAL(KIND=8) :: ZLHZ
REAL(KIND=8) :: ZLHZI
REAL(KIND=8) :: ZLHZW
REAL(KIND=8) :: ZLSTC
REAL(KIND=8) :: ZLSTT
REAL(KIND=8) :: ZLSTTI
REAL(KIND=8) :: ZLSTTW
REAL(KIND=8) :: ZPRS
REAL(KIND=8) :: ZQI
REAL(KIND=8) :: ZQL
REAL(KIND=8) :: ZQV
REAL(KIND=8) :: ZQVSAT
REAL(KIND=8) :: ZRDSV
REAL(KIND=8) :: ZRI
REAL(KIND=8) :: ZRL
REAL(KIND=8) :: ZRS
REAL(KIND=8) :: ZRV
REAL(KIND=8) :: ZTIN
REAL(KIND=8) :: ZTMAX
REAL(KIND=8) :: ZTMIN,folh,qs,es,fodles,thetapw_arp

REAL(KIND=8) pp,pt,pqv,pql,pqi
REAL(KIND=8) zrt,zcpt,zrrt,zs1,zcons,ztiter,zdel,zs2,zfunct,zpiter
!
! *
! ------------------------------------------------------------------
! I - CALCUL DES CONSTANTES DERIVEES DE CELLES ISSUES DE YOMCST ET
! CONSTANTES DE SECURITE.
!
! COMPUTATION OF CONSTANTS DERIVED FROM THOSE CONTAINED IN
! YOMCST AND SECURITY CONSTANTS.
!
zrdsv=rd/rv
zlsttw= folh (rtt, 0. )/rtt+rcw*rv/( folh (rtt, 0. )/rtt)
zlstti= folh (rtt, 1. )/rtt+rcs*rv/( folh (rtt, 1. )/rtt)
zlhzw= folh ( 0. , 0. )
zlhzi= folh ( 0. , 1. )
zknw=restt* folh (rtt, 0. )/(rv*rtt)
zkni=restt* folh (rtt, 1. )/(rv*rtt)
zkdw=rkappa*restt*( folh (rtt, 0. )/(rv*rtt))**2
zkdi=rkappa*restt*( folh (rtt, 1. )/(rv*rtt))**2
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
zdelta=max( 0. ,sign( 1. ,rtt-pt))
!
zql=max( 0. ,pql)
zqi=max( 0. ,pqi)
ztin=max(ztmin,min(ztmax,pt))
zprs=max(zepsp,pp)
zqvsat=qs(ztin,zprs)
zqv=max(zepsrh*zqvsat,pqv)
!
zrv=zqv/( 1. -zqv-zql-zqi)
zrl=zql/( 1. -zqv-zql-zqi)
zri=zqi/( 1. -zqv-zql-zqi)
zrt=zrv+zrl+zri
zcpt=rcpd+rcpv*zrt
zrrt=rd+rv*zrt
ze=(zrv*zprs)/(zrv+zrdsv)
zs1=zcpt*log(ztin)-rd*log(zprs-ze)-rv*zrt &
& *log(ze)-( folh (ztin, 0. )*zrl+ folh (ztin, 1. )*zri)/ztin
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
	zdelta=max( 0. ,sign( 1. ,rtt-ztiter))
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
zdelta=max( 0. ,sign( 1. ,rtt-ztiter))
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
zkappa=rkappa*( 1. +zrt* folh (ztiter,zdelta)/(rd &
& *ztiter))/( 1. +rkappa*zrt &
& * folh (ztiter,zdelta)**2/(rd*rv*ztiter**2))
zpiter=(zrdsv*zew/zrt)*(rtt/ztiter)**( 1. /zkappa) &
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
! RETURN TO THE REAL(KIND=8) PRESSURE.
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
zdelta=max( 0. ,sign( 1. ,zpiter-ratm))
!
zdlstt=(zdelta-zdel)*(zlstti-zlsttw)
zdel=zdelta
zs2=zs2+zdlstt*zrdsv*restt/(zpiter-restt)
zkappa=rkappa*( 1. +(zknw+zdelta*(zkni-zknw))/zpiter)/( 1.  &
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
& 	*ztiter**2)+zcws*rv*zlhz/zlh**2+(rcpv-zcws) &
& 	/ztiter)
	ztiter=ztiter-zf/zdf
enddo
!
! STOCKAGE DU RESULTAT.
! RESULT'S STORAGE.
!
thetapw_arp=ztiter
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
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	thetav en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PT
REAL(KIND=8) :: thetav,tv

thetav=tv(pt,pqv)*(ratm/pp)**(rd/rcpd)
end
function thetal(pp,pt,pqv,pqc)
! --------------------------------------------------------------
! **** *thetal* Fonction température potentielle avec prise en compte de la flottabilité des condensats.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode: 
!	Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press, 200 Madison Avenue, New York.
!	thetal calculé ici est celui associé à une transformation adiabatique humide réversible.
!	Si pqc est non nul, il est donc plus consistant d'avoir pqv=qsat.
! Externes:
! Auteur/author:   2001-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
!	pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie: 
!	thetal en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RV
USE CONSTANTES, ONLY : RTT
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) :: PQV
REAL(KIND=8) :: pqc
REAL(KIND=8) :: thetal,FOLH
REAL(KIND=8) :: zrt,zrl,ZKAPPA,ZGAMMA,zglace,ZLV,zmult1,zmult2,zmult3
!
!-------------------------------------------------
! zrt: rapport de mélange total: vapeur + liq + glace + pluie + ...
!-------------------------------------------------
!
zrt=(pqv+pqc)/( 1. -pqv-pqc)
!
!-------------------------------------------------
! zrl: rapport de mélange des condensats.
!-------------------------------------------------
!
zrl=pqc/( 1. -pqv-pqc)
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
zglace=max( 0. ,sign( 1. ,rtt-pt))
zlv=folh(pt,zglace)
!
!-------------------------------------------------
! thetal equ. (4.5.15) p121 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zmult1=( 1. -zrl/(rd/rv+zrt))**zkappa
if(zrl < zrt) then
	zmult2=( 1. -zrl/zrt)**(-zgamma)
else
	zmult2= 1. 
endif
zmult3=exp(-zlv*zrl/((rcpd+zrt*rcpv)*pt))
thetal=pt*(ratm/pp)**zkappa &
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
!	Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press, 200 Madison Avenue, New York.
!	Thetavl calculé ici est celui associé à une transformation adiabatique humide réversible.
!	Si pqc est non nul, il est donc plus consistant d'avoir pqv=qsat.
! Externes:
! Auteur/author:   2001-07, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
!	pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie: 
!	thetavl en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RATM
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RV
USE CONSTANTES, ONLY : RTT
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PT
REAL(KIND=8) :: PQV
REAL(KIND=8) :: pqc
REAL(KIND=8) :: thetavl,tv,FOLH
REAL(KIND=8) :: zrt,zrl,ZKAPPA,ZGAMMA,zglace,ZLV,zmult1,zmult2,zmult3,zmult4
!
!-------------------------------------------------
! zrt: rapport de mélange total: vapeur + liq + glace + pluie + ...
!-------------------------------------------------
!
zrt=(pqv+pqc)/( 1. -pqv-pqc)
!
!-------------------------------------------------
! zrl: rapport de mélange des condensats.
!-------------------------------------------------
!
zrl=pqc/( 1. -pqv-pqc)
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
zglace=max( 0. ,sign( 1. ,rtt-pt))
zlv=folh(pt,zglace)
!
!-------------------------------------------------
! Thetavl equ. (4.5.18) p122 Kerry A. Emanuel, "Atmospheric Convection", 1994 Oxford University Press.
!-------------------------------------------------
!
zmult1=( 1. -zrl/( 1. +zrt))
zmult2=( 1. -zrl/(rd/rv+zrt))**(zkappa- 1. )
if(zrl < zrt) then
	zmult3=( 1. -zrl/zrt)**(-zgamma)
else
	zmult3= 1. 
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
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	tv en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PT,tv
!
!-------------------------------------------------
! Expression de Tv.
!-------------------------------------------------
!
tv=pt*( 1. +(RV/RD- 1. )*pqv)
end
function tv_old(pt,pqv)
! --------------------------------------------------------------
! **** *tv_old* Fonction température virtuelle, aussi appelée température de densité.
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
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	tv_old en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PQV
REAL(KIND=8) :: zrv
REAL(KIND=8) :: PT,tv_old
!
!-------------------------------------------------
! Calcul des rapports de mélange.
!-------------------------------------------------
!
zrv=pqv/( 1. -pqv)
!
!-------------------------------------------------
! Expression de tv_old.
!-------------------------------------------------
!
tv_old=pt*( 1. +zrv*rv/rd)/( 1. +zrv)
end
function tw(pp,pt,pqv)
! --------------------------------------------------------------
! **** *tw* TEMPERATURE PSEUDO-ADIABATIQUE DU THERMOMETRE MOUILLE (point "bleu").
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
!	pp pression en Pa.
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
! En sortie: 
!	tw (K).
! --------------------------------------------------------------
implicit none
REAL(KIND=8) :: PP
REAL(KIND=8) :: PQV
REAL(KIND=8) :: PT
REAL(KIND=8) :: ZPCOND
REAL(KIND=8) :: ZTCOND,tw,t_evol_ad_hum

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
tw=t_evol_ad_hum(ztcond,zpcond,pp)
end
function tw_arp(pp,pt,pqv,pql,pqi)
! --------------------------------------------------------------
! **** *tw_arp* TEMPERATURE PSEUDO-ADIABATIQUE DU THERMOMETRE MOUILLE (point "bleu").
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
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RCS
USE CONSTANTES, ONLY : RCW
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RESTT
USE CONSTANTES, ONLY : RKAPPA
USE CONSTANTES, ONLY : RTT
USE CONSTANTES, ONLY : RV,NBITER
implicit none
INTEGER(KIND=4) :: JIT
REAL(KIND=8) :: ZCPLNTT
REAL(KIND=8) :: ZCWS
REAL(KIND=8) :: ZDELTA
REAL(KIND=8) :: ZDF
REAL(KIND=8) :: ZDLEW
REAL(KIND=8) :: ZDLSTT
REAL(KIND=8) :: ZE
REAL(KIND=8) :: ZEPSP
REAL(KIND=8) :: ZEPSRH
REAL(KIND=8) :: ZEW
REAL(KIND=8) :: ZF
REAL(KIND=8) :: ZKAPPA
REAL(KIND=8) :: ZKDI
REAL(KIND=8) :: ZKDW
REAL(KIND=8) :: ZKNI
REAL(KIND=8) :: ZKNW
REAL(KIND=8) :: ZLH
REAL(KIND=8) :: ZLHZ
REAL(KIND=8) :: ZLHZI
REAL(KIND=8) :: ZLHZW
REAL(KIND=8) :: ZLSTC
REAL(KIND=8) :: ZLSTT
REAL(KIND=8) :: ZLSTTI
REAL(KIND=8) :: ZLSTTW
REAL(KIND=8) :: ZPRS
REAL(KIND=8) :: ZQI
REAL(KIND=8) :: ZQL
REAL(KIND=8) :: ZQV
REAL(KIND=8) :: ZQVSAT
REAL(KIND=8) :: ZRDSV
REAL(KIND=8) :: ZRI
REAL(KIND=8) :: ZRL
REAL(KIND=8) :: ZRS
REAL(KIND=8) :: ZRV
REAL(KIND=8) :: ZTIN
REAL(KIND=8) :: ZTMAX
REAL(KIND=8) :: ZTMIN,tw_arp

REAL(KIND=8) pp,pt,pqv,pql,pqi,folh,qs,es,fodles
REAL(KIND=8) zrt,zcpt,zrrt,zs1,zcons,ztiter,zdel,zs2,zfunct,zpiter
!
! *
! ------------------------------------------------------------------
! I - CALCUL DES CONSTANTES DERIVEES DE CELLES ISSUES DE YOMCST ET
! CONSTANTES DE SECURITE.
!
! COMPUTATION OF CONSTANTS DERIVED FROM THOSE CONTAINED IN
! YOMCST AND SECURITY CONSTANTS.
!
zrdsv=rd/rv
zlsttw= folh (rtt, 0. )/rtt+rcw*rv/( folh (rtt, 0. )/rtt)
zlstti= folh (rtt, 1. )/rtt+rcs*rv/( folh (rtt, 1. )/rtt)
zlhzw= folh ( 0. , 0. )
zlhzi= folh ( 0. , 1. )
zknw=restt* folh (rtt, 0. )/(rv*rtt)
zkni=restt* folh (rtt, 1. )/(rv*rtt)
zkdw=rkappa*restt*( folh (rtt, 0. )/(rv*rtt))**2
zkdi=rkappa*restt*( folh (rtt, 1. )/(rv*rtt))**2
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
zdelta=max( 0. ,sign( 1. ,rtt-pt))
!
zql=max( 0. ,pql)
zqi=max( 0. ,pqi)
ztin=max(ztmin,min(ztmax,pt))
zprs=max(zepsp,pp)
zqvsat=qs(ztin,zprs)
zqv=max(zepsrh*zqvsat,pqv)
!
zrv=zqv/( 1. -zqv-zql-zqi)
zrl=zql/( 1. -zqv-zql-zqi)
zri=zqi/( 1. -zqv-zql-zqi)
zrt=zrv+zrl+zri
zcpt=rcpd+rcpv*zrt
zrrt=rd+rv*zrt
ze=(zrv*zprs)/(zrv+zrdsv)
zs1=zcpt*log(ztin)-rd*log(zprs-ze)-rv*zrt &
& *log(ze)-( folh (ztin, 0. )*zrl+ folh (ztin, 1. )*zri)/ztin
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
	zdelta=max( 0. ,sign( 1. ,rtt-ztiter))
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
zdelta=max( 0. ,sign( 1. ,rtt-ztiter))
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
zkappa=rkappa*( 1. +zrt* folh (ztiter,zdelta)/(rd &
& *ztiter))/( 1. +rkappa*zrt &
& * folh (ztiter,zdelta)**2/(rd*rv*ztiter**2))
zpiter=(zrdsv*zew/zrt)*(rtt/ztiter)**( 1. /zkappa) &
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
! RETURN TO THE REAL(KIND=8) PRESSURE.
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
zdelta=max( 0. ,sign( 1. ,zpiter-pp))
!
zdlstt=(zdelta-zdel)*(zlstti-zlsttw)
zdel=zdelta
zs2=zs2+zdlstt*zrdsv*restt/(zpiter-restt)
zkappa=rkappa*( 1. +(zknw+zdelta*(zkni-zknw))/zpiter)/( 1.  &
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
& 	*ztiter**2)+zcws*rv*zlhz/zlh**2+(rcpv-zcws) &
& 	/ztiter)
	ztiter=ztiter-zf/zdf
enddo
!
! STOCKAGE DU RESULTAT.
! RESULT'S STORAGE.
!
tw_arp=ztiter
end
function tvl(pt,pqv,pqc)
! --------------------------------------------------------------
! **** *tvl* Fonction température de densité: température virtuelle plus effets de flottabilité des condensats.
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
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
!	pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie: 
!	tvl en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PQV,pqc
REAL(KIND=8) :: PT,tvl
!
!-------------------------------------------------
! Expression de tvl.
!-------------------------------------------------
!
tvl=pt*( 1. +(RV/RD- 1. )*pqv-pqc)
end
function tvl_old(pt,pqv,pqc)
! --------------------------------------------------------------
! **** *tvl_old* Fonction température de densité: température virtuelle plus effets de flottabilité des condensats.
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
!	pt température en K.
!	pqv humidité spécifique de la vapeur d'eau (sans dimension).
!	pqc humidité spécifique de la somme de tous les condensats ayant atteint leur vitesse limite (qliq+qice+qrain+...) (sans dimension).
! En sortie: 
!	tvl_old en K.
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RV
implicit none
REAL(KIND=8) :: PQV,pqc
REAL(KIND=8) :: zrv,zrc
REAL(KIND=8) :: PT,tvl_old
!
!-------------------------------------------------
! Calcul des rapports de mélange.
!-------------------------------------------------
!
zrv=pqv/( 1. -pqv-pqc)
zrc=pqc/( 1. -pqv-pqc)
!
!-------------------------------------------------
! Expression de tvl_old.
!-------------------------------------------------
!
tvl_old=pt*( 1. +zrv*rv/rd)/( 1. +zrv+zrc)
end
function t_evol_ad_hum(pt0,pp0,pp1)
! --------------------------------------------------------------
! **** *t_evol_ad_hum* Calcul de l'état final d'une évolution pseudo-adiabatique humide.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
!	On résout en T 
!	     f(T)=cp*(T-T0)+L*(q-q0)+phi-phi0=0
!	soit f(T)=cp*(T-T0)+L*(q-q0)-R*T*log(p/p0)=0
!	avec la contrainte q=qs(T,p),
!	et sachant que q0=qs(T0,p0).
!	On résout par la méthode de Newton, en itérant
!	T --> T-f(T)/f'(T), avec pour point de départ T0.
! Externes:
! Auteur/author:   2000-09, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree: 
!	pt0: température de départ (K).
!	pp0: pression de départ (Pa).
!	pp1: pression d'arrivée (Pa).
! En sortie:
!	température d'arrivée (K).
! --------------------------------------------------------------
USE CONSTANTES, ONLY : RCPD
USE CONSTANTES, ONLY : RCPV
USE CONSTANTES, ONLY : RD
USE CONSTANTES, ONLY : RTT
USE CONSTANTES, ONLY : RV
implicit none
INTEGER(KIND=4) :: IETAPES
INTEGER(KIND=4) :: JETAPES
INTEGER(KIND=4) :: JIT,itermax
LOGICAL :: llfin_adiab
REAL(KIND=8) :: pp1,zp1
REAL(KIND=8) :: PP0,zp0
REAL(KIND=8) :: PT0
REAL(KIND=8) :: zglace
REAL(KIND=8) :: ZETAPE
REAL(KIND=8) :: ZLOG
REAL(KIND=8) :: ZP_ARRIVEE
REAL(KIND=8) :: ZP_DEPART
REAL(KIND=8) :: ZT
REAL(KIND=8) :: ZT_DEPART,t_evol_ad_hum
REAL(KIND=8) :: zt_prec
REAL(KIND=8) :: zderi,zf0,zf1,delta_h_ad_hum,ztderi,zxt,zptop,zqs,t_evol_ad_seche
!
!-------------------------------------------------
! Sécurité: si la pression descend en-deça d'un seuil donné
! la vapeur d'eau également. L'évolution est voisine
! du cas sec. Il vaut mieux alors traiter l'évolution de façon adiabatique:
! les fonctions humides ont un comportement à la limite, lorsque p > 0
! qui ne retrouve que difficilement le cas sec, pour des raisons
! de précision, de développements limités, etc...
! Donc si la pression initiale ou finale est inférieure à zptop,
! on traite une partie de l'évolution de façon adiabatique.
!-------------------------------------------------
!
zptop=15000.
if(pp0 < zptop) then
	!
	!-------------------------------------------------
	! Evolution adiabatique sèche de pp0 à zptop.
	!-------------------------------------------------
	!
	zp0=zptop
	zqs= 0. 
	zt=t_evol_ad_seche(pt0,zqs,pp0,zptop)
else
	zp0=pp0
	zt=pt0
endif
if(pp1 < zptop) then
	!
	!-------------------------------------------------
	! Evolution adiabatique sèche de zptop à pp1.
	!-------------------------------------------------
	!
	zp1=zptop
	llfin_adiab=.true.
else
	zp1=pp1
	llfin_adiab=.false.
endif
!
!-------------------------------------------------
! L'écart de pression à effectuer doit être
! cassé en suffisamment d'étapes pour que le calcul
! discret soit suffisamment précis.
!-------------------------------------------------
!
zetape=500. ! pas de pression conseillé (Pa).
ietapes=nint(abs(zp1-zp0)/zetape)+1
do jetapes=1,ietapes
	zp_depart=zp0+(zp1-zp0)*real(jetapes-1)/real(ietapes)
	zp_arrivee=zp0+(zp1-zp0)*real(jetapes)/real(ietapes)
	zt_depart=zt
	zlog=log(zp_arrivee/zp_depart)
	!
	!-------------------------------------------------
	! Chaleur latente.
	!-------------------------------------------------
	!
	zglace=max( 0. ,sign( 1. ,rtt-zt_depart))
	if(.false.) then
		!
		!-------------------------------------------------
		! Mode mise au point.
		! On écrit sur fichier la courbe fonction de T
		! dont on cherche ici le zéro.
		!-------------------------------------------------
		!
		do zxt=200.,400.,3.
			zf0=delta_h_ad_hum(zp_arrivee,zxt,zp_depart,zt_depart,zglace,zlog)
			write(100+jetapes,*) zxt,zf0
		enddo
	endif
	itermax=15
	do jit=1,itermax
		!
		!-------------------------------------------------
		! Itération de Newton. On résout delta_h_ad_hum = 0.
		!-------------------------------------------------
		!
		zf0=delta_h_ad_hum(zp_arrivee,zt,zp_depart,zt_depart,zglace,zlog)
		ztderi=zt+5.
		zf1=delta_h_ad_hum(zp_arrivee,ztderi,zp_depart,zt_depart,zglace,zlog)
		zderi=(zf1-zf0)/(ztderi-zt)
		!write(*,fmt='(a,/,80g13.5)') 'Debug: jetapes,zp_depart,zp_arrivee,jit,zt,zf0,zf1,zderi = ',jetapes,zp_depart,zp_arrivee,jit,zt,zf0,zf1,zderi
		!
		!-------------------------------------------------
		! La fonction dont on cherche le zéro est convexe.
		! Elle est donc a priori favorable à une recherche de zéro
		! par la méthode de Newton. 
		! Elle comporte un seul zéro. Donc sa dérivée est positive
		! au lieu du zéro.
		! Cependant sa dérivée peut être négative, pour les valeurs faibles
		! de T. Donc si l'ébauche est trop froide, l'algorithme
		! ne converge pas.
		! Donc ci-dessous, si la dérivée est négative on force une ébauche
		! plus grande.
		!-------------------------------------------------
		!
		zt_prec=zt
		if(zderi <= 0.) then
			zt=400.
		else
			zt=zt-zf0/zderi
		endif
		if(zt < 100. .or. zt > 400.) then
			zt=400.
		endif
		!
		!-------------------------------------------------
		! On sort de la boucle de Newton
		! si on a la solution à epsilon près.
		!-------------------------------------------------
		!
		if(abs(zt-zt_prec) < 0.01) exit
		if(jit == itermax) then
			write(*,fmt=*) 't_evol_ad_hum/ATTENTION: non convergence de l''algorithme de Newton après ',itermax,' itérations'
			write(*,fmt=*) '	pt0,zp0,zp1=',pt0,zp0,zp1
			write(*,fmt=*) '	t_evol_ad_hum=',zt
		endif
	enddo
enddo
if(llfin_adiab) then
	!
	!-------------------------------------------------
	! Evolution adiabatique sèche de zptop à pp1.
	!-------------------------------------------------
	!
	zqs= 0. 
	zt=t_evol_ad_seche(zt,zqs,zptop,pp1)
endif
t_evol_ad_hum=zt
end
