!OPTIONS NODOUBLE
program ddhi
! --------------------------------------------------------------------------
! **** *DDHI*  Interpretation de donnees DDH.
! --------------------------------------------------------------------------
! Sujet:    Conversion d'unites pour les articles de DDH
! selon le contenu du fichier clficc afin de rendre
! l'interpretation plus aisee.
! Calcul des moyenne, ecart-type, etc... des champs convertis.
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! Methode:
! --------
! Externes: /
! ---------
! Auteur:           92-02, J.M. Piriou.
! -------
! Modifications:    94-10, J.M. Piriou: lecture d'un lfa au lieu d'un LFP.
! --------------------------------------------------------------------------
implicit none
CHARACTER*200 :: CL1
CHARACTER*200 :: CL3
CHARACTER*200 :: CLCHAL
CHARACTER*200 :: CLCONV
CHARACTER*200 :: CLECHEA
CHARACTER*200 :: CLECT
CHARACTER*200 :: CLFICC
CHARACTER*200 :: CLFICD
CHARACTER*200 :: CLFICM
CHARACTER*200 :: CLFICS
CHARACTER*200 :: CLLEG
CHARACTER*200 :: CLLOC
CHARACTER*200 :: CLMAX
CHARACTER*200 :: CLMIN
CHARACTER*200 :: CLMOY
CHARACTER*200 :: CLNOMA
CHARACTER*200 :: CLNOMAFS
CHARACTER*200 :: CLOPT
CHARACTER*200 :: CLOUTFD
CHARACTER*200 :: CLOUTNO

CHARACTER*200 :: CLOUTTV
CHARACTER*200 :: CLRCM
CHARACTER*200 :: CLSOL
CHARACTER*200 :: CLSOR
CHARACTER*200 :: CLSORD
CHARACTER*200 :: CLSYST
CHARACTER*200 :: CLTYPE
CHARACTER*200 :: CLUNIT
CHARACTER*200 :: CLZE
CHARACTER*200 :: CLZUE
INTEGER(KIND=4) :: IAMQ
INTEGER(KIND=4) :: IB
INTEGER(KIND=4) :: IBARRE
INTEGER(KIND=4) :: ICOMM
INTEGER(KIND=4) :: ICOO
INTEGER(KIND=4) :: IDATEREF
INTEGER(KIND=4) :: IDOM
INTEGER(KIND=4) :: IDOML
INTEGER(KIND=4) :: IECART
INTEGER(KIND=4) :: IECHLOG
INTEGER(KIND=4) :: IECR
INTEGER(KIND=4) :: IERR
INTEGER(KIND=4) :: IFINL
INTEGER(KIND=4) :: IGOL
INTEGER(KIND=4) :: IINTX
INTEGER(KIND=4) :: IINTY
INTEGER(KIND=4) :: IL1
INTEGER(KIND=4) :: IL3
INTEGER(KIND=4) :: ILART
INTEGER(KIND=4) :: ILCOO
INTEGER(KIND=4) :: ILCOO1
INTEGER(KIND=4) :: ILCOO2
INTEGER(KIND=4) :: ILCT
INTEGER(KIND=4) :: ILECHEA
INTEGER(KIND=4) :: ILECT
INTEGER(KIND=4) :: ILEV
INTEGER(KIND=4) :: ILEV2
INTEGER(KIND=4) :: ILEVM
INTEGER(KIND=4) :: ILEVM2
INTEGER(KIND=4) :: ILFICD
INTEGER(KIND=4) :: ILFICS
INTEGER(KIND=4) :: ILISCONV
INTEGER(KIND=4) :: ILISLC
INTEGER(KIND=4) :: ILLEG
INTEGER(KIND=4) :: ILMAX
INTEGER(KIND=4) :: ILMIN
INTEGER(KIND=4) :: ILMOY
INTEGER(KIND=4) :: ILNAMX
INTEGER(KIND=4) :: ILONG
INTEGER(KIND=4) :: ILONGF
INTEGER(KIND=4) :: ILONGV
INTEGER(KIND=4) :: ILOPT
INTEGER(KIND=4) :: ILRCM
INTEGER(KIND=4) :: ILSOR
INTEGER(KIND=4) :: ILUNIT
INTEGER(KIND=4) :: ILZE
INTEGER(KIND=4) :: IMAXF
INTEGER(KIND=4) :: IMAXV
INTEGER(KIND=4) :: IMOD
INTEGER(KIND=4) :: IMODV
INTEGER(KIND=4) :: INOMVS
INTEGER(KIND=4) :: IOKDOC
INTEGER(KIND=4) :: IOKLISCONV
INTEGER(KIND=4) :: IOKLISLC
INTEGER(KIND=4) :: IPOS
INTEGER(KIND=4) :: IREP
INTEGER(KIND=4) :: IRESUL
INTEGER(KIND=4) :: ISSSSS
INTEGER(KIND=4) :: ITAILLE
INTEGER(KIND=4) :: ITYPE
INTEGER(KIND=4) :: ITYPMOY
INTEGER(KIND=4) :: IUL1
INTEGER(KIND=4) :: IUL3
INTEGER(KIND=4) :: IULB
INTEGER(KIND=4) :: IULC
INTEGER(KIND=4) :: IULENT
INTEGER(KIND=4) :: IULM
INTEGER(KIND=4) :: IULSOR
INTEGER(KIND=4) :: IULTIT
INTEGER(KIND=4) :: JARG
INTEGER(KIND=4) :: JART
INTEGER(KIND=4) :: JB
INTEGER(KIND=4) :: JCHAMP
INTEGER(KIND=4) :: JCOO
INTEGER(KIND=4) :: JDOC
INTEGER(KIND=4) :: JDOM
INTEGER(KIND=4) :: JLEV
INTEGER(KIND=4) :: JLIS
INTEGER(KIND=4) :: JLISCONV
INTEGER(KIND=4) :: JLISLC
INTEGER(KIND=4) :: JPCOO
INTEGER(KIND=4) :: JVAR
LOGICAL :: LL1N
LOGICAL :: LLAQUA
LOGICAL :: LLBIL
LOGICAL :: LLCOODEF
LOGICAL :: LLDEBUG
LOGICAL :: LLELEV
LOGICAL :: LLEX
LOGICAL :: LLLIS
LOGICAL :: LLPS
LOGICAL :: LLSORFDTA
LOGICAL :: LLVCT0
REAL(KIND=8) :: ZCMU
REAL(KIND=8) :: ZCOEC
REAL(KIND=8) :: ZCOEFDDHI
REAL(KIND=8) :: ZCOEFMU
REAL(KIND=8) :: ZCPD
REAL(KIND=8) :: ZECART
REAL(KIND=8) :: ZECH
REAL(KIND=8) :: ZECHDV
REAL(KIND=8) :: ZECHELLE
REAL(KIND=8) :: ZECHO
REAL(KIND=8) :: ZECT
REAL(KIND=8) :: ZG
REAL(KIND=8) :: ZMAX
REAL(KIND=8) :: ZMIN
REAL(KIND=8) :: ZMOY
REAL(KIND=8) :: ZNORP
REAL(KIND=8) :: ZNORZ
REAL(KIND=8) :: ZPOI
REAL(KIND=8) :: ZRCM
REAL(KIND=8) :: ZRD
REAL(KIND=8) :: ZSOMMAS
REAL(KIND=8) :: ZSOMX
REAL(KIND=8) :: ZSOMX2
REAL(KIND=8) :: ZVALSOM
REAL(KIND=8) :: ZVC
REAL(KIND=8) :: ZX

#include"ddhpar.h"
parameter(jpcoo=3)
!
character*240 clarg(jparg)
character *03 clconvu
character *03 clconvs
character *200 clnamx
character *200 clint
character *139 clnomat ! 139: nombre de caracteres des articles de la liste de
character *16 cladcou
character *01 clfctct ! champ à tracer ou non.
character *01 clfct2c ! fonctions de deux champs.
character *01 clfcttv ! traitement de la verticale.
character *01 clfctno ! normalisation.
character *13 clmnemo ! mnémonique du champ.
character *13 clnom1 ! champ1 des fcts de deux champs.
character *13 clnom2 ! champ2 des fcts de deux champs.
character *60 cllegfi ! légende finale à afficher.
character *15 clunite ! unité de la grandeur finale.
character *13 cllislc(jpnomct) ! lignes de la liste des champs utilisateur.
character *200 cllislcc(jpnomct) ! titre du champ fourni par l'utilisateur.
character *139 cllisconv(jpnomct)
character *200 clart(jpnomct)
character*1 clbif
character*1 clut ! unité de temps (J pour jours, A pour années).
!
INTEGER(KIND=4) idocfi(17)
INTEGER(KIND=4) idatef(11)
integer*4 system ! pour l'appel vers le systeme UNIX.
REAL(KIND=8) zdocd(jpdoc)
REAL(KIND=8) zdocdf(jpdoc,jpdom) ! articles de documentation des domaines (tableau tota
!
REAL(KIND=8) zminmme(6)
!
REAL(KIND=8) zmoyz1(jpprod)
REAL(KIND=8) zmoyz2(jpprod)
REAL(KIND=8) zmoyz3(jpprod)
!
REAL(KIND=8) zpre0(jpprod) ! champ vpp0 unidim.
REAL(KIND=8) zpre1(jpprod) ! champ vpp1 unidim.
REAL(KIND=8) zprec(jpprod) ! champ ppp unidim.
!
REAL(KIND=8) zvct0u(jpprod) ! champ vct0 unidim.
REAL(KIND=8) zvct1u(jpprod) ! champ vct1 unidim.
REAL(KIND=8) zvct0(jplev,jpdom) ! champ vct0 bidim.
REAL(KIND=8) zvct1(jplev,jpdom) ! champ vct1 bidim.
!
REAL(KIND=8) zcoop0v(jplev,jpdom) ! coordonnee verticale masse initiale niveau variables.
REAL(KIND=8) zcoop1v(jplev,jpdom) ! coordonnee verticale masse finale niveau variables.
REAL(KIND=8) zcoopcv(jplev,jpdom) ! coordonnee verticale masse cumulee niveau variables
REAL(KIND=8) zcoop0f(jplev2,jpdom) ! coordonnee verticale masse initiale niveau flux.
REAL(KIND=8) zcoop1f(jplev2,jpdom) ! coordonnee verticale masse finale niveau flux.
REAL(KIND=8) zcoopcf(jplev2,jpdom) ! coordonnee verticale masse cumulee niveau flux.
!
REAL(KIND=8) zcoop0vu(jpprod) ! id. zcoop0v sauf unidim.
REAL(KIND=8) zcoop1vu(jpprod) ! id. zcoop1v sauf unidim.
REAL(KIND=8) zcoopcvu(jpprod) ! id. zcoopcv sauf unidim.
REAL(KIND=8) zcoop0fu(jpprod) ! id. zcoop0f sauf unidim.
REAL(KIND=8) zcoop1fu(jpprod) ! id. zcoop1f sauf unidim.
REAL(KIND=8) zcoopcfu(jpprod) ! id. zcoopcf sauf unidim.
!
REAL(KIND=8) zz0(jpprod) ! champ z0 unidim.
REAL(KIND=8) zz1(jpprod) ! champ z1 unidim.
!
!-------------------------------------------------
! On définit un champ altitude de la surface.
! Ce champ peut être différent au début et à la fin
! de la prévision, non parce que l'orographie
! évolue (!) mais parce que dans le fichier
! DDH n'est pas porté l'orographie de surface
! mais le géopotentiel atmosphérique.
! On est donc obligé d'estimer l'orographie
! de surface à partir du géopotentiel du plus bas niveau,
! et cette estimation dépend de T, donc de l'échéance de prévision.
!-------------------------------------------------
!
REAL(KIND=8) zzsurf0(jpdom) ! altitude initiale de la surface.
REAL(KIND=8) zzsurf1(jpdom) ! altitude finale de la surface.
REAL(KIND=8) zzsurfc(jpdom) ! altitude moyenne de la surface.
!
REAL(KIND=8) zpsurf0(jpdom) ! pression initiale de la surface.
REAL(KIND=8) zpsurf1(jpdom) ! pression finale de la surface.
REAL(KIND=8) zpsurfc(jpdom) ! pression moyenne de la surface.
!
REAL(KIND=8) zcooz0v(jplev,jpdom) ! coordonnee verticale z initiale niveau variables.
REAL(KIND=8) zcooz1v(jplev,jpdom) ! coordonnee verticale z finale niveau variables.
REAL(KIND=8) zcoozcv(jplev,jpdom) ! coordonnee verticale z cumulee niveau variables.
REAL(KIND=8) zcooz0f(jplev2,jpdom) ! coordonnee verticale z initiale niveau flux.
REAL(KIND=8) zcooz1f(jplev2,jpdom) ! coordonnee verticale z finale niveau flux.
REAL(KIND=8) zcoozcf(jplev2,jpdom) ! coordonnee verticale z cumulee niveau flux.
!
REAL(KIND=8) zcooz0vu(jpprod) ! id. zcooz0v sauf unidim.
REAL(KIND=8) zcooz1vu(jpprod) ! id. zcooz1v sauf unidim.
REAL(KIND=8) zcoozcvu(jpprod) ! id. zcoozcv sauf unidim.
REAL(KIND=8) zcooz0fu(jpprod) ! id. zcooz0f sauf unidim.
REAL(KIND=8) zcooz1fu(jpprod) ! id. zcooz1f sauf unidim.
REAL(KIND=8) zcoozcfu(jpprod) ! id. zcoozcf sauf unidim.
!
REAL(KIND=8) zcoon0vu(jpprod) ! id. zcoon0v sauf unidim.
REAL(KIND=8) zcoon1vu(jpprod) ! id. zcoon1v sauf unidim.
REAL(KIND=8) zcooncvu(jpprod) ! id. zcooncv sauf unidim.
REAL(KIND=8) zcoon0fu(jpprod) ! id. zcoon0f sauf unidim.
REAL(KIND=8) zcoon1fu(jpprod) ! id. zcoon1f sauf unidim.
REAL(KIND=8) zcooncfu(jpprod) ! id. zcooncf sauf unidim.
!
REAL(KIND=8) zsols(jpdom) ! tableau de donnees au sol.
REAL(KIND=8) zpros(jpdom) ! tableau de proportion de surface du sol.
!
REAL(KIND=8) zcoet(jpcoo) ! coefficients de conversion temporelle pour les jpcoo coordo
character*10 clcoo(jpcoo) ! type de coordonnee pour les jpcoo coordonnees.
REAL(KIND=8) zcoo(jpcoo+1) ! reels a ecrire sur le fichier de sortie.
!
REAL(KIND=8) zchacf(jpprod) ! champ courant (vers lfaecr).
!
! Initialisation par defaut.
!
clficd='DHFZO.lfa'
clopt='ddhlfa2dd'
clficc='lc'
clconvu='OUI'
clconvs='NON'
clfics=' '
llcoodef=.true. ! vrai si les coordonnées sont celles par défaut.
clcoo(1)='NON'
clcoo(2)='NON'
clcoo(3)='NON'
clficm='DDH.lismoi'
llbil=.false.
lllis=.false. ! vrai si l'utilisateur souhaite la sortie de la seule liste des champs.
lldebug=.false. ! mode debug: verbeux!...
idateref=0
zcoefddhi=1. ! coefficient multiplicateur fourni depuis la ligne commande.
llaqua=.false. ! vrai si DDH d'aquaplanète.
llelev=.false. ! vrai si la verticale Z doit être donnée en élévation et non altitude.
!
! Obtention des parametres d'entree par ligne de commande.
!
ierr=0
do jarg=1,jparg
	clarg(jarg)=' '
	call getargp(jarg,clarg(jarg))
	if(clarg(jarg)(1:1) /= ' ') then
		!
		! L'argument numero jarg est non vide.
		!
		if(clarg(jarg)(1:len_trim(clarg(jarg))) == '-elev') then
			llelev=.true.
		elseif(clarg(jarg)(1:len_trim(clarg(jarg))) == '-debug') then
			lldebug=.true.
		elseif(clarg(jarg)(1:2) == '-e') then
			clficd=clarg(jarg)(3:)
		elseif(clarg(jarg)(1:2) == '-L') then
			lllis=.true.
		elseif(clarg(jarg)(1:2) == '-l') then
			clficc=clarg(jarg)(3:)
		elseif(clarg(jarg)(1:2) == '-s') then
			clfics=clarg(jarg)(3:)
		elseif(clarg(jarg)(1:2) == '-m') then
			read(clarg(jarg)(3:),fmt=*) zcoefddhi
		elseif(clarg(jarg)(1:2) == '-c') then
			clloc=clarg(jarg)(3:)
			if(clloc(1:index(clloc,' ')) == 'OUI') then
			elseif(clloc(1:index(clloc,' ')) == 'NON') then
			elseif(clloc(1:index(clloc,' ')) == 'SOL') then
			elseif(clloc(1:index(clloc,' ')) == 'SOM') then
			else
				ierr=1
				print*,'ERREUR: argument -c errone!...'
			endif
			clconvu=clloc
		elseif(clarg(jarg)(1:5) == '-aqua') then
			llaqua=.true.
		elseif(clarg(jarg)(1:2) == '-S') then
			clloc=clarg(jarg)(3:)
			if(clloc(1:index(clloc,' ')) == 'OUI') then
			elseif(clloc(1:index(clloc,' ')) == 'NON') then
			else
				ierr=1
				print*,'ERREUR: argument -S errone!...'
			endif
			clconvs=clloc
		elseif(clarg(jarg)(1:2) == '-o') then
			clloc=clarg(jarg)(3:)
			if(clloc(1:index(clloc,' ')) == 'ddhlfa2xyv') then
			elseif(clloc(1:index(clloc,' ')) == 'ddhlfa2dd') then
			elseif(clloc(1:index(clloc,' ')) == 'BIL') then
				llbil=.true.
				icoo=2
				clcoo(1)='HDOM'
				clcoo(2)='VN'
				llcoodef=.false.
			else
				ierr=1
				print*,'ERREUR: argument -o errone!...'
			endif
			clopt=clloc
		elseif(clarg(jarg)(1:2) == '-1') then
			clloc=clarg(jarg)(3:)
			icoo=1
			llcoodef=.false.
			if(clloc(1:index(clloc,' ')) == 'VP') then
			elseif(clloc(1:index(clloc,' ')) == 'VZ') then
			elseif(clloc(1:index(clloc,' ')) == 'VN') then
			elseif(clloc(1:index(clloc,' ')) == 'HLAT') then
			elseif(clloc(1:index(clloc,' ')) == 'HLON') then
			elseif(clloc(1:index(clloc,' ')) == 'HDOM') then
			elseif(clloc(1:index(clloc,' ')) == 'HDIS') then
			elseif(clloc(1:index(clloc,' ')) == 'TJ') then
				zcoet(icoo)=86400.
			elseif(clloc(1:index(clloc,' ')) == 'TH') then
				zcoet(icoo)=3600.
			elseif(clloc(1:index(clloc,' ')) == 'TS') then
				zcoet(icoo)=1.
			elseif(clloc(1:index(clloc,' ')) == 'NON') then
			elseif(clloc(1:index(clloc,' ')) == 'BA') then
			elseif(clloc(1:1) == 'B') then
				read(clloc(2:index(clloc,' ')),fmt='(a1,a1,i8)') clbif,clut,idateref
			else
				ierr=1
				print*,'ERREUR: argument -1 errone!...'
			endif
			clcoo(icoo)=clloc
		elseif(clarg(jarg)(1:2) == '-2') then
			clloc=clarg(jarg)(3:)
			icoo=2
			llcoodef=.false.
			if(clloc(1:index(clloc,' ')) == 'VP') then
			elseif(clloc(1:index(clloc,' ')) == 'VZ') then
			elseif(clloc(1:index(clloc,' ')) == 'VN') then
			elseif(clloc(1:index(clloc,' ')) == 'HLAT') then
			elseif(clloc(1:index(clloc,' ')) == 'HLON') then
			elseif(clloc(1:index(clloc,' ')) == 'HDOM') then
			elseif(clloc(1:index(clloc,' ')) == 'HDIS') then
			elseif(clloc(1:index(clloc,' ')) == 'TJ') then
				zcoet(icoo)=86400.
			elseif(clloc(1:index(clloc,' ')) == 'TH') then
				zcoet(icoo)=3600.
			elseif(clloc(1:index(clloc,' ')) == 'TS') then
				zcoet(icoo)=1.
			elseif(clloc(1:index(clloc,' ')) == 'NON') then
			elseif(clloc(1:index(clloc,' ')) == 'BA') then
			elseif(clloc(1:1) == 'B') then
				read(clloc(2:index(clloc,' ')),fmt='(a1,a1,i8)') clbif,clut,idateref
			else
				ierr=1
				print*,'ERREUR: argument -2 errone!...'
			endif
			clcoo(icoo)=clloc
		elseif(clarg(jarg)(1:2) == '-3') then
			clloc=clarg(jarg)(3:)
			icoo=3
			llcoodef=.false.
			if(clloc(1:index(clloc,' ')) == 'VP') then
			elseif(clloc(1:index(clloc,' ')) == 'VZ') then
			elseif(clloc(1:index(clloc,' ')) == 'VN') then
			elseif(clloc(1:index(clloc,' ')) == 'HLAT') then
			elseif(clloc(1:index(clloc,' ')) == 'HLON') then
			elseif(clloc(1:index(clloc,' ')) == 'HDOM') then
			elseif(clloc(1:index(clloc,' ')) == 'HDIS') then
			elseif(clloc(1:index(clloc,' ')) == 'TJ') then
				zcoet(icoo)=86400.
			elseif(clloc(1:index(clloc,' ')) == 'TH') then
				zcoet(icoo)=3600.
			elseif(clloc(1:index(clloc,' ')) == 'TS') then
				zcoet(icoo)=1.
			elseif(clloc(1:index(clloc,' ')) == 'NON') then
			elseif(clloc(1:index(clloc,' ')) == 'BA') then
			elseif(clloc(1:1) == 'B') then
				read(clloc(2:index(clloc,' ')),fmt='(a1,a1,i8)') clbif,clut,idateref
			else
				ierr=1
				print*,'ERREUR: argument -3 errone!...'
			endif
			clcoo(icoo)=clloc
		elseif(clarg(jarg)(1:2) == '-r') then
			clficm=clarg(jarg)(3:)
		else
			!
			! L'argument n'a pas été tapé comme "-"
			! suivi de caractères.
			! On suppose par défaut qu'il s'agit
			! du nom du fichier DDH d'entrée.
			!
			clficd=clarg(jarg)
		endif
	endif
enddo
if(lllis) then
	!
	! Chargement de la liste de conversion.
	!
	call lisc(jpnomct,cllisconv,ilisconv)
	do jlis=1,ilisconv
		clsor=cllisconv(jlis)(5:17)//' # '//cllisconv(jlis)(44:103)
		ilsor=len_trim(clsor)
		write(*,'(a)') clsor(1:ilsor)
	enddo
	stop
endif
ilopt=len_trim(clopt)
!
! Initialisation du nom de fichier de sortie
! si celui-ci n'a pas ete fourni par l'utilisateur.
!
ilficd=len_trim(clficd)
if(clfics == ' '.and.llbil) then
	clfics=clficd(1:index(clficd,' ')-1)//'.bil'
elseif(clfics == ' ') then
	clfics=clficd(1:ilficd)//'.tmp'
endif
if(clarg(1)(1:1) == ' '.or.ierr == 1) then
	!
	! L'utilisateur n'a tape aucun argument.
	!
	write(*,'(a)') ' '
	write(*,'(a)') 'Interpretation d''un fichier de DDH.'
	write(*,'(a)') 'On passe ici des unites extensives en masse et temps,'
	write(*,'(a)') 'qui sont celles des articles de fichier DDH,'
	write(*,'(a)') 'a des unites intensives (par exemple des K/jour).'
	write(*,'(a)') ' '
	write(*,'(a)') 'Utilisation: ddhi [-e]ficddh -o -l -m -c -S -s -1 -2 -3 -elev -r -L -aqua -debug'
	write(*,'(a)') ' '
	write(*,'(a)') 'avec'
	write(*,'(a)') '  ficddh nom du fichier lfa de DDH d''entree.   '
	write(*,'(2a)') '     Defaut: ',clficd(1:ilficd)
	write(*,'(a)') '  -o option de conversion (ddhlfa2xyv, ddhlfa2dd, BIL).'
	write(*,'(a)') '     Defaut: ddhlfa2dd'
	write(*,'(a)') '  -l fichier-liste des champs a tracer.'
	write(*,'(a)') '     Defaut: lc'
	write(*,'(a)') '     Le fichier-liste d''entree peut etre inexistant,'
	write(*,'(a)') '     auquel cas aucun champ atmospherique ne sera traite.'
	write(*,'(a)') '  -m coefficient multiplicateur de tous les champs tracés.'
	write(*,'(a)') '     Defaut: 1'
	write(*,'(a)') '  -L sortie sur output standard de la liste des champs tracables.'
	write(*,'(a)') '  -c conversion d''unites (OUI, NON, SOL, SOM).'
	write(*,'(a)') '     Defaut: OUI'
	write(*,'(a)') '  -S trace des donnees sol (OUI, NON).'
	write(*,'(a)') '     Defaut: NON'
	write(*,'(a)') '  -s prefixe des fichiers de sortie.'
	write(*,'(a)') '     Defaut: nom du fichier d''entree + .tmp'
	write(*,'(a)') '  -1 coordonnee 1: (VP, VZ, VN, HLAT, HLON,'
	write(*,'(a)') '                  HDOM, HDIS, TJ, TH, TS, BA, BxyD, NON).'
	write(*,'(a)') '                  avec VP: verticale pression; VZ: verticale altitude'
	write(*,'(a)') '                       VN: verticale niveaux; HLAT: latitude'
	write(*,'(a)') '                       HLON: longitude; HDOM: numéro de domaine'
	write(*,'(a)') '                       HDIS: distance de grand cercle terrestre au premier domaine'
	write(*,'(a)') '                       TJ: durée de prévision en jours'
	write(*,'(a)') '                       TH: durée de prévision en heures'
	write(*,'(a)') '                       BA: base en années réelles:'
	write(*,'(a)') '                           AAAA + (MM-1)/12. + (QQ-1)/365.2425 + HH/8765.82 + MM/525949.2.'
	write(*,'(a)') '                       BxyD: durée (en jours si y=J ou années si y=A)'
	write(*,'(a)') '                             entre la base et la date D (au format AAAAMMQQ),'
	write(*,'(a)') '                             la base étant celle du fichier (si x=I)'
	write(*,'(a)') '                             ou celle du fichier + durée de prévision (si x=F)'
	write(*,'(a)') '     Defaut: HLAT.'
	write(*,'(a)') '  -2 coordonnee 2: (VP, VZ, VN, HLAT, HLON,'
	write(*,'(a)') '                  HDOM, HDIS, TJ, TH, TS, BxyD, NON).'
	write(*,'(a)') '     Defaut: VP.'
	write(*,'(a)') '  -3 coordonnee 3: (VP, VZ, VN, HLAT, HLON,'
	write(*,'(a)') '                  HDOM, HDIS, TJ, TH, TS, BxyD, NON).'
	write(*,'(a)') '     Defaut: NON.'
	write(*,'(a)') '  -elev si l''on veut que la coordonnée verticale z soit une élévation (i.e. au-dessus de la surface).'
	write(*,'(a)') '        Par défaut cette coordonnée verticale z est une altitude (i.e. au-dessus du niveau de la mer).'
	write(*,'(a)') '  -r fichier de resultats en clair.'
	write(*,'(a)') '     Defaut: DDH.lismoi'
	write(*,'(a)') '  -aqua mode "aquaplanete": on ne veut pas de contours des continents'
	write(*,'(a)') '                            lors des traces horizontaux.'
	write(*,'(a)') '  -debug mode debug: verbeux!...'
	write(*,'(a)') ' Fichier-liste (option -l):'
	write(*,'(a)') ' 	VxxD et VxxM: écarts entre les variables intensives finales et initiales.'
	write(*,'(a)') ' 	VxxF        : écarts entre les variables extensives finales et initiales (mode bilan).'
	write(*,'(a)') 'Exemples:'
	write(*,'(a)') '	ddhi Fic1 -llc -SOUI -cNON pour interpreter le fichier Fic1. '
	write(*,'(a)') '	ddhi Fic1 -llc -SOUI -cNON -m0.86 pour interpreter le fichier Fic1 en multipliant par 0.86. '
	write(*,'(a)') '	ddhi Fic1 -llc -1BIJ19960801 pour interpreter le fichier Fic1,'
	write(*,'(a)') '	  première coordonnée de sortie:'
	write(*,'(a)') '	  écart en jours entre la base du fichier DDH et 1996-08-01.'
	write(*,'(a)') '	ddhi Fic1 -llc -1BFA19960801 pour interpreter le fichier Fic1,'
	write(*,'(a)') '	  première coordonnée de sortie:'
	write(*,'(a)') '	  écart en années entre la base + échéance du fichier DDH et 1996-08-01.'
	write(*,'(a)') '	ddhi -L pour avoir la liste des champs tracables.'
	write(*,'(a)') '------------------------------------------------------'
	stop
endif
print*,'----------------------'
print*,'---DDHI-CHAMPS--------'
print*,'----------------------'
!
! Unites logiques.
!
iulm=2
iulb=15
iulc=3
iul3=8
iul1=14
!
! Fichier lfa  de DDH d'entree
!
ilficd=len_trim(clficd)
print*,'Fichier d''entree: ',clficd(1:ilficd)
call lfaouv(iul1,clficd,'R')
if(lldebug) call lfames(iul1,2)
!
! Echeances et types de domaines.
!
call lfalecc(iul1,'INDICE EXPERIENCE',1,clnamx,ilong,irep)
ilnamx=len_trim(clnamx)
call lfaleci(iul1,'DATE',11,idatef,ilong,irep)
isssss=idatef(4)*3600+idatef(5)*60
iamq=10000*idatef(1)+100*idatef(2)+idatef(3)
!
! --------------------------------------------------------------------------
!
! Determination de la duree du run en secondes.
!
! On lit la duree du run sur le fichier de DDH.
call lfalecr(iul1,'ECHEANCE',1,zech,ilong,irep)
!
! Echéance caractéristique des "delta de variables".
!
call lfacas(iul1,'ECHEANCEDV',cltype,ilong,irep) ! on regarde si l'article est dans le fichier.
if(irep == 0) then
	!
	! L'article est dans le fichier.
	! On y lit l'échéance.
	!
	call lfalecr(iul1,'ECHEANCEDV',1,zechdv,ilong,irep)
else
	!
	! L'article n'est pas dans le fichier.
	! L'échéance est prise égale à l'écheance nominale 'ECHEANCE'.
	!
	zechdv=zech
endif
if(idateref /= 0) then
	!
	! L'utilisateur a fourni une date
	! de référence par rapport à laquelle
	! sont à calculer des écarts.
	!
	if(clbif == 'I') then
		!
		! L'écart est à calculer par rapport
		! à la base du fichier DDH.
		! Ecart entre la base DDH et idateref à 0h.
		!
		call ecartd(idateref,iamq,1,iecart)
		zecart=real(iecart)+real(isssss)/86400.
		if(clut == 'A') then
			!
			!-------------------------------------------------
			! On veut l'écart en années et non en jours.
			!-------------------------------------------------
			!
			zecart=zecart/365.2425
		elseif(clut == 'J') then
		else
			print*,'ddhi/ERREUR: unité de temps non reconnue 1: ',clut,'!...'
			stop 'call abort'
		endif
	elseif(clbif == 'F') then
		!
		! L'écart est à calculer par rapport
		! à la base + échéance du fichier DDH.
		! Ecart entre la base DDH et idateref.
		!
		call ecartd(idateref,iamq,1,iecart)
		zecart=real(iecart)+real(isssss)/86400.
		!
		! A cet ecart on ajoute l'échéance du fichier DDH.
		!
		zecart=zecart+zech/86400.
		if(clut == 'A') then
			!
			!-------------------------------------------------
			! On veut l'écart en années et non en jours.
			!-------------------------------------------------
			!
			zecart=zecart/365.2425
		elseif(clut == 'J') then
		else
			print*,'ddhi/ERREUR: unité de temps non reconnue 2: ',clut,'!...'
			stop 'call abort'
		endif
	else
		print*,'DDHI/ERREUR: la coordonnée B',clbif,' n''existe pas!...'
		print*,'Attendu: BI ou BF!...'
		stop 'call abort'
	endif
else
     zecart=0.
endif
idocfi=0
call lfaleci(iul1,'DOCFICHIER',17,idocfi,ilong,irep)
itype=idocfi(1)
ilev=idocfi(6)
ilev2=ilev+1
idom=idocfi(15)
!
! Nombre de points pour l'éventuelle interpolation par un outil de tracé.
!
iintx=nint(real(idom)*2.) ! interpolation en X.
iinty=nint(real(ilev)*2.) ! interpolation en Y.
!
! Contrôle des dimensions statiques.
!
if(ilev > jplev) then
	print*,'ERREUR: recompiler avec une valeur plus grande de jplev!...'
	print*,ilev,jplev
	stop ! abort
endif
if(idom > jpdom) then
	print*,'ERREUR: recompiler avec une valeur plus grande de jpdom!...'
	print*,idom,jpdom
	stop ! abort
endif
!
!-------------------------------------------------
! Détermination des coordonnées de sortie.
!-------------------------------------------------
!
if(llcoodef) then
	!
	! Les coordonnées sont par défaut (l'utilisateur
	! n'a pas imposé les siennes).
	! On choisit un type de coordonnées adapté
	! au fichier courant.
	!
	ll1n=ilev == 1.or.clconvu == 'SOL'.or.clconvu == 'SOM' ! vrai si un seul niveau de sortie.
	if(ll1n.and.idom == 1) then
		!
		! Un niveau, un domaine.
		!
		clcoo(1)='NON'
		clcoo(2)='NON'
		clcoo(3)='NON'
	elseif(ll1n) then
		!
		! Un niveau, plusieurs domaines.
		!
		if(itype == 6) then
			!
			! Fichier zonal.
			!
			clcoo(1)='HLAT'
			clcoo(2)='NON'
			clcoo(3)='NON'
		elseif(itype == 1) then
			!
			! Fichier domaines limités.
			!
			clcoo(1)='HLON'
			clcoo(2)='HLAT'
			clcoo(3)='NON'
		else
			print*,'DDHI/ERREUR: nombre de domaines > 1 dans un fichier global!...'
			stop 'call abort'
		endif
	elseif(idom == 1) then
		!
		! Plusieurs niveaux, un domaine.
		!
		clcoo(1)='VP'
		clcoo(2)='NON'
		clcoo(3)='NON'
	else
		!
		! Plusieurs niveaux, plusieurs domaines.
		!
		clcoo(1)='HLAT'
		clcoo(2)='VP'
		clcoo(3)='NON'
	endif
endif
ilcoo1=len_trim(clcoo(1))
ilcoo2=len_trim(clcoo(2))
!
! Ouverture du lfa de sortie.
!
call lfaouv(iul3,'.ddhi.tmp','W')
call lfapreci(iul3,jpprecint)
call lfaprecr(iul3,jpprecree)
call lfaecrc(iul3,'CONVERSION EFFECTUEE',clconvu,1)
call lfaecrc(iul3,'INDICE EXPERIENCE',clnamx,1)
call lfaecri(iul3,'DATE',idatef,11)
call lfaecri(iul3,'TYPE DE FICHIER',itype,1)
call lfaecri(iul3,'NOMBRE DE NIVEAUX VERTICAUX',ilev,1)
call lfaecri(iul3,'NOMBRE DE DOMAINES',idom,1)
!
! Fichier formatte clficm qui va recevoir                     .
! les resultats en clair: moyenne, ecart-type, etc...
!
if(lldebug) open(iulm,file=clficm,form='formatted',status='unknown')
!
! Fichier formatte qui va recevoir                     .
! les resultats de bilan.
!
if(llbil) open(iulb,file=clfics,form='formatted',status='unknown')
if(lldebug) then
write(iulm,*) '-------------------------------------------------'
if(itype == 1) then
	write(iulm,fmt=*) 'DIAGNOSTICS EN DOMAINES LIMITES'
elseif(itype == 5) then
	write(iulm,fmt=*) 'DIAGNOSTICS DOMAINE GLOBAL'
elseif(itype == 6) then
	write(iulm,fmt=*) 'DIAGNOSTICS ZONAUX'
else
	call stoperr('Type de fichier de DDH non reconnu')
endif
write(iulm,fmt=*) 'Nombre de domaines: ',idom
write(iulm,fmt=*) 'Nombre de niveaux : ',idocfi(6)
write(iulm,fmt=*) 'Run: ',clnamx(1:ilnamx)
write(iulm,fmt=*) 'Base:', &
& idatef(1), &
& idatef(2), &
& idatef(3), &
& idatef(4), &
& idatef(5)
endif
call lfaecrr(iul3,'ECHEANCE',zech,1)
if(lldebug) then
write(iulm,fmt=*) 'Duree du run en secondes:',zech
write(iulm,fmt=*) '                heures  :',zech/3600.
write(iulm,fmt=*) '                jours   :',zech/86400.
endif
zg=9.80665
znorp=zg/100. ! normalisation de la pression: resultat en hPa.
znorz=1./zg/1000. ! normalisation de la coordonnee z: resultat en km.
!
! Articles de documentation sur les domaines.
!
do jdom=1,idom
	write(cladcou,fmt='(A4,I3.3)') 'DOCD',jdom
	call lfalecr(iul1,cladcou,jpdoc,zdocd,ilong,irep)
	call lfaecrr(iul3,cladcou,zdocd,ilong)
enddo
!
! Masse.
!
cladcou='VPP0'
call lfalecr(iul1,cladcou,jpprod,zpre0,ilong,irep)
cladcou='VPP1'
call lfalecr(iul1,cladcou,jpprod,zpre1,ilong,irep)
cladcou='PPP'
call lfalecr(iul1,cladcou,jpprod,zprec,ilong,irep)
!
! Z.
!
cladcou='VEP0'
call lfalecr(iul1,cladcou,jpprod,zz0,ilong,irep)
cladcou='VEP1'
call lfalecr(iul1,cladcou,jpprod,zz1,ilong,irep)
!
! Température.
!
cladcou='VCT0'
call lfacas(iul1,cladcou,cltype,ilong,irep) ! on regarde si l'article est dans le fichier.
if(irep == 0) then
	call lfalecr(iul1,cladcou,jpprod,zvct0u,ilong,irep)
	cladcou='VCT1'
	call lfalecr(iul1,cladcou,jpprod,zvct1u,ilong,irep)
	llvct0=.true.
else
	llvct0=.false.
endif
!
! Passage 1D > 2D.
!
ib=0
do jdom=1,idom
	do jlev=1,ilev
		ib=ib+1
		!
		! Pression.
		!
		zcoop0v(jlev,jdom)=zpre0(ib)*znorp
		zcoop1v(jlev,jdom)=zpre1(ib)*znorp
		zcoopcv(jlev,jdom)=zprec(ib)*znorp/zech
		!
		! Z.
		!
		zcooz0v(jlev,jdom)=zz0(ib)*znorz/zpre0(ib)
		zcooz1v(jlev,jdom)=zz1(ib)*znorz/zpre1(ib)
		zcoozcv(jlev,jdom)=zz1(ib)*znorz/zpre1(ib)
		!
		! Température.
		!
		if(llvct0) then
			zcpd=1004.70886
			zvct0(jlev,jdom)=zvct0u(ib)/zpre0(ib)/zcpd
			zvct1(jlev,jdom)=zvct1u(ib)/zpre1(ib)/zcpd
		endif
	enddo
	ierr=0
	if(zcoop0v(ilev,jdom) == 0.) then
		print*,'DDHI/ATTENTION: pression initiale domaine ',jdom,' nulle!...'
	endif
	if(zcoop1v(ilev,jdom) == 0.) then
		print*,'DDHI/ATTENTION: pression finale domaine ',jdom,' nulle!...'
	endif
	if(zcoopcv(ilev,jdom) == 0.) then
		print*,'DDHI/ATTENTION: pression cumulee domaine ',jdom,' nulle!...'
	endif
enddo
if(ierr == 1) stop ! abort
!
! Integrale verticale de la coordonnee pression, niveaux de flux.
!
do jdom=1,idom
	zcoop0f(1,jdom)=0.
	zcoop1f(1,jdom)=0.
	zcoopcf(1,jdom)=0.
	do jlev=2,ilev+1
		zcoop0f(jlev,jdom)=zcoop0f(jlev-1,jdom)+zcoop0v(jlev-1,jdom)
		zcoop1f(jlev,jdom)=zcoop1f(jlev-1,jdom)+zcoop1v(jlev-1,jdom)
		zcoopcf(jlev,jdom)=zcoopcf(jlev-1,jdom)+zcoopcv(jlev-1,jdom)
	enddo
	!
	!-------------------------------------------------
	! Pression de surface, en Pa.
	!-------------------------------------------------
	!
	zpsurf0(jdom)=zcoop0f(ilev+1,jdom)*100.
	zpsurf1(jdom)=zcoop1f(ilev+1,jdom)*100.
	zpsurfc(jdom)=zcoopcf(ilev+1,jdom)*100.
	if(lldebug) then
		write(*,fmt=*) 'Domaine ',jdom
		write(*,fmt=*) '	Pression de surface initiale=',zpsurf0(jdom),' Pa'
		write(*,fmt=*) '	Pression de surface moyenne =',zpsurfc(jdom),' Pa'
		write(*,fmt=*) '	Pression de surface finale  =',zpsurf1(jdom),' Pa'
	endif
enddo
!
! Coordonnee pression, niveaux de variables.
!
do jdom=1,idom
	do jlev=1,ilev
		zcoop0v(jlev,jdom)=0.5*(zcoop0f(jlev,jdom)+zcoop0f(jlev+1,jdom))
		zcoop1v(jlev,jdom)=0.5*(zcoop1f(jlev,jdom)+zcoop1f(jlev+1,jdom))
		zcoopcv(jlev,jdom)=0.5*(zcoopcf(jlev,jdom)+zcoopcf(jlev+1,jdom))
	enddo
enddo
!
! Interpolation des coordonnees niveaux variables
! sur les niveaux de flux.
!
do jdom=1,idom
	! Sommet Z.
	if(ilev > 1) then
		zcooz0f(1,jdom)=1.5*zcooz0v(1,jdom)-0.5*zcooz0v(2,jdom)
		zcooz1f(1,jdom)=1.5*zcooz1v(1,jdom)-0.5*zcooz1v(2,jdom)
		zcoozcf(1,jdom)=zcooz1f(1,jdom)
	else
		zcooz0f(1,jdom)=2.*zcooz0v(1,jdom)
		zcooz1f(1,jdom)=2.*zcooz1v(1,jdom)
		zcoozcf(1,jdom)=zcooz1f(1,jdom)
	endif
	do jlev=2,ilev2-1
		! Courant Z.
		zcooz0f(jlev,jdom)=0.5*(zcooz0v(jlev-1,jdom)+zcooz0v(jlev,jdom))
		zcooz1f(jlev,jdom)=0.5*(zcooz1v(jlev-1,jdom)+zcooz1v(jlev,jdom))
		zcoozcf(jlev,jdom)=zcooz1f(jlev,jdom)
	enddo
	!
	!-------------------------------------------------
	! Estimation de l'altitude de la surface, à partir
	! de celle du niveau le plus bas et de la pression,
	! en utilisant l'hydrostatique.
	!-------------------------------------------------
	!
	if(ilev > 1 .and. llvct0) then
		zrd=287.0597
		zzsurf0(jdom)=zcooz0v(ilev,jdom)*1000.-0.5*zrd*zvct0(ilev,jdom)/zg &
		& *log(zcoop0f(ilev+1,jdom)/zcoop0f(ilev,jdom))
		zzsurf1(jdom)=zcooz1v(ilev,jdom)*1000.-0.5*zrd*zvct1(ilev,jdom)/zg &
		& *log(zcoop1f(ilev+1,jdom)/zcoop1f(ilev,jdom))
		zzsurfc(jdom)=zzsurf0(jdom)
	else
		zzsurf0(jdom)=zcooz0v(ilev,jdom)*1000.
		zzsurf1(jdom)=zcooz1v(ilev,jdom)*1000.
		zzsurfc(jdom)=zzsurf0(jdom)
	endif
	if(lldebug) then
		write(*,fmt=*) 'Domaine ',jdom
		write(*,fmt=*) '	Altitude initiale de la surface=',zzsurf0(jdom),' m'
		write(*,fmt=*) '	Altitude finale   de la surface=',zzsurf1(jdom),' m'
	endif
	! Base Z.
	zcooz0f(ilev2,jdom)=zzsurf0(jdom)/1000.
	zcooz1f(ilev2,jdom)=zzsurf1(jdom)/1000.
	zcoozcf(ilev2,jdom)=zcooz1f(ilev2,jdom)
enddo
if(llelev) then
	!
	!-------------------------------------------------
	! L'utilisateur veut l'élévation et non l'altitude.
	! On soustrait donc l'altitude la surface à la coordonnée verticale z.
	!-------------------------------------------------
	!
	do jdom=1,idom
		do jlev=1,ilev
			zcooz0v(jlev,jdom)=zcooz0v(jlev,jdom)-zzsurf0(jdom)/1000.
			zcooz1v(jlev,jdom)=zcooz1v(jlev,jdom)-zzsurf1(jdom)/1000.
			zcoozcv(jlev,jdom)=zcoozcv(jlev,jdom)-zzsurfc(jdom)/1000.
		enddo
		do jlev=1,ilev2
			zcooz0f(jlev,jdom)=zcooz0f(jlev,jdom)-zzsurf0(jdom)/1000.
			zcooz1f(jlev,jdom)=zcooz1f(jlev,jdom)-zzsurf1(jdom)/1000.
			zcoozcf(jlev,jdom)=zcoozcf(jlev,jdom)-zzsurfc(jdom)/1000.
		enddo
	enddo
endif
!
! On recrit les tableaux unidimensionnels
! maintenant que l'integrale verticale est effectuee.
!
ib=0
do jdom=1,idom
	do jlev=1,ilev
		ib=ib+1
		! Pression.
		zcoop0vu(ib)=zcoop0v(jlev,jdom)
		zcoop1vu(ib)=zcoop1v(jlev,jdom)
		zcoopcvu(ib)=zcoopcv(jlev,jdom)
		! Z.
		zcooz0vu(ib)=zcooz0v(jlev,jdom)
		zcooz1vu(ib)=zcooz1v(jlev,jdom)
		zcoozcvu(ib)=zcoozcv(jlev,jdom)
		! Niveaux.
		zcoon0vu(ib)=jlev
		zcoon1vu(ib)=jlev
		zcooncvu(ib)=jlev
	enddo
enddo
ib=0
do jdom=1,idom
	do jlev=1,ilev2
		ib=ib+1
		! Pression.
		zcoop0fu(ib)=zcoop0f(jlev,jdom)
		zcoop1fu(ib)=zcoop1f(jlev,jdom)
		zcoopcfu(ib)=zcoopcf(jlev,jdom)
		! Z.
		zcooz0fu(ib)=zcooz0f(jlev,jdom)
		zcooz1fu(ib)=zcooz1f(jlev,jdom)
		zcoozcfu(ib)=zcoozcf(jlev,jdom)
		! Niveaux.
		zcoon0fu(ib)=jlev-1
		zcoon1fu(ib)=jlev-1
		zcooncfu(ib)=jlev-1
	enddo
enddo
!
! Ecriture de la coordonnee pression sur le lfa.
!
imaxv=ilev*idom
imaxf=ilev2*idom
! Pression.
call lfaecrr(iul3,'COOR-P0V',zcoop0vu,imaxv)
call lfaecrr(iul3,'COOR-P1V',zcoop1vu,imaxv)
call lfaecrr(iul3,'COOR-PCV',zcoopcvu,imaxv)
call lfaecrr(iul3,'COOR-P0F',zcoop0fu,imaxf)
call lfaecrr(iul3,'COOR-P1F',zcoop1fu,imaxf)
call lfaecrr(iul3,'COOR-PCF',zcoopcfu,imaxf)
! Z.
call lfaecrr(iul3,'COOR-Z0V',zcooz0vu,imaxv)
call lfaecrr(iul3,'COOR-Z1V',zcooz1vu,imaxv)
call lfaecrr(iul3,'COOR-ZCV',zcoozcvu,imaxv)
call lfaecrr(iul3,'COOR-Z0F',zcooz0fu,imaxf)
call lfaecrr(iul3,'COOR-Z1F',zcooz1fu,imaxf)
call lfaecrr(iul3,'COOR-ZCF',zcoozcfu,imaxf)
! Niveaux.
call lfaecrr(iul3,'COOR-N0V',zcoon0vu,imaxv)
call lfaecrr(iul3,'COOR-N1V',zcoon1vu,imaxv)
call lfaecrr(iul3,'COOR-NCV',zcooncvu,imaxv)
call lfaecrr(iul3,'COOR-N0F',zcoon0fu,imaxf)
call lfaecrr(iul3,'COOR-N1F',zcoon1fu,imaxf)
call lfaecrr(iul3,'COOR-NCF',zcooncfu,imaxf)
!
! On rend non fatale toute erreur de lecture du fichier.
!
call lfaerf(iul1,.false.)
!
! Fichier-liste clficc des champs a estimer et(ou) tracer
! sur le tableau cllislc
!
inquire(file=clficc,exist=llex)
ilislc=0
if(llex) then
	open(iulc,file=clficc,form='formatted',status='old')
  635 	read(iulc,fmt='(a)',end=130) clint
	!
	! On cherche la position d'un éventuel caractère
	! marquant le début d'une zone commentaire
	! sur la ligne.
	!
	if(clint(1:1) == ' '.or.clint(1:1) == '	'.or.clint(1:1) == '#') then
		!
		! Ligne de commentaire.
		!
	else
		!
		! Ligne non de commentaire.
		!
		icomm=index(clint,'#')
		if(icomm == 0) then
			!
			! Pas de commentaire sur la ligne exécutable.
			! La fin de ligne est celle physique
			! de la chaîne.
			!
			ifinl=len(clint)
		else
			!
			! On considère que la fin de ligne
			! est à gauche du commentaire.
			!
			ifinl=icomm-1
		endif
		ilislc=ilislc+1
		if(ilislc > jpnomct) then
			print*,'DDHI/ERREUR: recompiler avec une valeur plus grande de jpnomct!...'
			print*,ilislc,jpnomct
			stop 'call abort'
		endif
		ibarre=index(clint,'/')
		if(ibarre == 0) then
			!
			! Pas de "/" sur la ligne exécutable.
			! La fin de ligne est celle physique
			! de la chaîne.
			!
			cllislc(ilislc)=clint(1:ifinl)
			cllislcc(ilislc)=' '
		else
			!
			! "/" sur la ligne exécutable.
			!
			cllislc(ilislc)=clint(1:ibarre-1)
			cllislcc(ilislc)=clint(ibarre+1:ifinl)
		endif
	endif
	goto 635
  130 	continue
	close(iulc)
endif
!
! Chargement de la liste de conversion.
!
call lisc(jpnomct,cllisconv,ilisconv)
!
! A titre informatif pour l'utilisateur,
! on teste si tous les champs a tracer
! sont bien tracables.
!
do jlislc=1,ilislc
	ioklisconv=0
	do jlisconv=1,ilisconv
		if(cllisconv(jlisconv)(05:17) == cllislc(jlislc) &
& 		.and.cllisconv(jlisconv)(1:1) /= '''' &
& 		.and.cllisconv(jlisconv)(1:1) /= 'X') then
			ioklisconv=jlisconv
		endif
	enddo
	if(ioklisconv == 0) then
		ilct=len_trim(cllislc(jlislc))
		print*,'DDHI/ATTENTION: article ' &
& 		,cllislc(jlislc)(1:ilct),' absent de la liste de conversion!...'
	endif
enddo
!
! Boucle sur les champs a tracer.
!
do jlisconv=1,ilisconv
	!
	! On teste si le nom du champ est bien l'un de ceux
	! demandes par l'utilisateur (tableau cllislc)
	!
	ioklisconv=0
	ioklislc=0
	do jlislc=1,ilislc
		if(cllisconv(jlisconv)(05:17) == cllislc(jlislc) &
& 		.and.cllisconv(jlisconv)(1:1) /= '''' &
& 		.and.cllisconv(jlisconv)(1:1) /= 'X') then
			ioklisconv=jlisconv
			ioklislc=jlislc
		endif
	enddo
	if(ioklisconv > 0) then
		!
		!-------------------------------------------------
		! Champ à tracer: type VCT0, FCTTUR, etc...
		!-------------------------------------------------
		!
		read(cllisconv(ioklisconv),fmt=1400) clfctct,clfct2c,clfcttv, &
& 		clfctno,clmnemo,clnom1,clnom2,cllegfi,clunite, &
& 		zcoefmu,iechlog
 1400 		format(4a1,3a13,a60,a15,f18.6,i3)
		!
		! Legende des opérateurs de travail sur les champs:
		! clfctct: inutile pour ddhi.
		! clfct2c: opérations de deux champs.
		! .	I: aucune
		! .	S: c1+c2
		! .	D: c2-c1
		! .	F: (c2-c1)/(t tendances (article ECHEANCE))
		! .	G: (c2-c1)/(t variables (article ECHEANCEDV))
		! .	N: c2/vpp1-c1/vpp0
		! .	T: (c2/vpp1-c1/vpp0)/(t tendances (article ECHEANCE))
		! .	U: (c2/vpp1-c1/vpp0)/(t variables (article ECHEANCEDV))
		! .	R: c2/c1
		! clfcttv: traitement de la verticale.
		! .	I: aucun
		! .	C: cumul selon la verticale
		! .	T: calcul de l'ecart (niveau)-(niveau-1)
		! .	F: écart niveau JLEV - niveau 0
		! clfctno: normalisation.
		! .	I: aucune
		! .   0: VPP0
		! .   1: VPP1
		! .   P: PPP
		! .   M: PPP/(t tendances (article ECHEANCE))
		! .   D: t tendances (article ECHEANCE)
		! .   V: t variables (article ECHEANCEDV)
		! .   X: (PPP/t_tendances)/(-0.5*(Vxx0/VPP0+Vxx1/VPP1))
		! clmnemo: mnémonique du champ (son nom dans la liste d'entrée à ddhi).
		! clnom1: nom du champ1 dans le fichier de DDH.
		! clnom2: nom du champ2 dans le fichier de DDH.
		! cllegfi: nom en clair du champ dans le tracé de sortie.
		! clunite: unité du champ de sortie.
		! zcoefmu: coefficient multiplicatif à appliquer pour obtenir l'unité ci-dessus.
		! iechlog: puissance de 10 à appliquer.
		!
		if((clmnemo(2:3) == 'A1'.and.idocfi(3) == 0) &
& 		.or.(clmnemo(2:3) == 'A2'.and.idocfi(3) == 0) &
& 		.or.(clmnemo(2:3) == 'A3'.and.idocfi(3) == 0) &
& 		.or.(clmnemo(2:3) == 'SS'.and.idocfi(4) == 0)) then
			!
			! L'utilisateur a demandé de traiter
			! des champs qui, d'après l'autodocumentation
			! du fichier, ne peuvent y être.
			! Afin de na pas lancer un "lfalecr" inutile,
			! on passe directement au champ suivant.
			!
			print*,'DDHI/ATTENTION: champ ',clmnemo(1:13),' ignoré.'
			goto 338
		endif
		if(llbil) then
			!
			! Mode bilan.
			!
			! zcoefmu=1.
			! iechlog=0
			! clunite='SI'
			! if(lldebug) write(78,*) 'Coefs bilan'
		elseif(clconvu == 'NON') then
			!
			! L'utilisateur veut les valeurs brutes du fichier
			!
			clfcttv='I'
			clfctno='I'
			zcoefmu=1.
			iechlog=0
			clunite='SI'
		elseif(clconvu == 'SOL'.or.clconvu == 'SOM') then
			!
			! L'utilisateur veut les valeurs brutes du fichier
			!
			if(clmnemo(1:1) == 'F') then
				clfcttv='I'
				clfctno='D'
				zcoefmu=1.
				iechlog=0
				clunite='SI'
			elseif(clmnemo(1:1) == 'V') then
			elseif(clmnemo(1:1) == 'T') then
			elseif(clmnemo(1:1) == 'P') then
			else
				print*,'DDHI/ERREUR: type de mnémonique inconnu!...'
				print*,clmnemo
				stop 'call abort'
			endif
		elseif(clconvu == 'OUI') then
		else
			print*,'DDHI/ERREUR: type de conversion inconnu!...'
			print*,clconvu
			stop 'call abort'
		endif
		call lfalecr(iul1,clnom1,jpprod,zmoyz1,ilong,irep)
		ilevm=ilong
		if(irep /= 0) then
			!
			! Article inexistant.
			!
			goto 338
		endif
		!
		! --------------------------------------------------------------------------
		!
		! Conversion d'unites, cumul vertical, etc...
		!
		! Fonctions de deux champs
		!
		if(clfct2c /= 'I') then
			! Il faut faire la combinee de deux champs
			! Lecture du deuxieme champ
			cladcou(1:16)=clnom2
			call lfalecr(iul1,cladcou,jpprod,zmoyz2,ilong,irep)
			if(irep /= 0) then
				!
				! Article inexistant.
				!
				goto 338
			endif
			ilevm=ilong
			if(clfct2c == 'S') then
				!
				! Il faut faire la somme de deux champs
				!
				do jlev=1,ilevm
					if(lldebug) write(78,*) 'zone somme jlev=',jlev,' zmoyz1=',zmoyz1(jlev),' zmoyz2=',zmoyz2(jlev),' zmoyz3=',zmoyz3(jlev)
					zmoyz3(jlev)=zmoyz1(jlev)+zmoyz2(jlev)
				enddo
				cloutfd=' +'
			elseif(clfct2c == 'D') then
				!
				! Il faut faire la difference de deux champs
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=zmoyz1(jlev)-zmoyz2(jlev)
					if(lldebug) write(78,*) 'zone diff jlev=',jlev,' zmoyz1=',zmoyz1(jlev),' zmoyz2=',zmoyz2(jlev),' zmoyz3=',zmoyz3(jlev)
				enddo
				cloutfd=' -D'
			elseif(clfct2c == 'F') then
				!
				! Il faut faire la difference de deux champs
				! puis diviser par la durée du run.
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=(zmoyz1(jlev)-zmoyz2(jlev))/zech
					if(lldebug) write(78,*) 'zone diff jlev=',jlev,' zmoyz1=',zmoyz1(jlev),' zmoyz2=',zmoyz2(jlev),' zmoyz3=',zmoyz3(jlev)
				enddo
				cloutfd=' -F'
			elseif(clfct2c == 'G') then
				!
				! Il faut faire la difference de deux champs
				! puis diviser par la durée du run (écarts de variables).
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=(zmoyz1(jlev)-zmoyz2(jlev))/zechdv
					if(lldebug) write(78,*) 'zone diff jlev=',jlev,' zmoyz1=',zmoyz1(jlev),' zmoyz2=',zmoyz2(jlev),' zmoyz3=',zmoyz3(jlev)
				enddo
				cloutfd=' -G'
			elseif(clfct2c == 'N') then
				!
				! Il faut faire la difference des deux champs,
				! normalisés respectivement par VPP1 et VPP0.
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=zmoyz1(jlev)/zpre1(jlev)-zmoyz2(jlev)/zpre0(jlev)
				enddo
				cloutfd=' -N'
			elseif(clfct2c == 'T') then
				!
				! Il faut faire la difference des deux champs,
				! normalisés respectivement par VPP1 et VPP0,
				! puis par la durée du run.
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=(zmoyz1(jlev)/zpre1(jlev)-zmoyz2(jlev)/zpre0(jlev))/zech
				enddo
				cloutfd=' -T'
			elseif(clfct2c == 'U') then
				!
				! Il faut faire la difference des deux champs,
				! normalisés respectivement par VPP1 et VPP0,
				! puis par la durée du run (durée des écarts de variables).
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=(zmoyz1(jlev)/zpre1(jlev)-zmoyz2(jlev)/zpre0(jlev))/zechdv
				enddo
				cloutfd=' -U'
			elseif(clfct2c == 'R') then
				!
				! Il faut faire le rapport de deux champs
				!
				do jlev=1,ilevm
					zmoyz3(jlev)=zmoyz1(jlev)/zmoyz2(jlev)
					if(lldebug) write(78,*) 'zone rapp jlev=',jlev,' zmoyz1=',zmoyz1(jlev),' zmoyz2=',zmoyz2(jlev),' zmoyz3=',zmoyz3(jlev)
				enddo
				cloutfd=' /'
			else
				print*,trim(cllisconv(ioklisconv))
				call stoperr('Combinee de champs inconnue!...')
			endif
		else
			!
			! Pas de fct de deux champs a executer
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz1(jlev)
			enddo
			cloutfd='ABSENCE'
		endif
		!
		! Traitement de la verticale
		!
		if(ilong == ilev*idom) then
			imodv=ilev
		else
			imodv=ilev+1
		endif
		if(clfcttv == 'C') then
			!
			! Cumul selon la verticale.
			!
			do jlev=1,ilevm
				imod=mod(jlev-1,imodv)
				if(imod /= 0) then
					zmoyz3(jlev)=zmoyz3(jlev)+zmoyz3(jlev-1)
					if(lldebug) write(78,*) 'zone vert C jlev=',jlev,' zmoyz3=',zmoyz3(jlev)
				endif
			enddo
			clouttv=' (cumul sommet>niveau)*C'
			ilevm2=ilevm
		elseif(clfcttv == 'T') then
			!
			! Calcul de l'ecart (niveau)-(niveau-1)
			!
			iecr=0
			do jlev=1,ilevm
				imod=mod(jlev-1,imodv)
				if(imod /= 0) then
					iecr=iecr+1
					zmoyz3(iecr)=-zmoyz3(jlev)+zmoyz3(jlev-1)
					if(lldebug) write(78,*) 'zone vert T jlev=',jlev,' zmoyz3=',zmoyz3(jlev)
				endif
			enddo
			clouttv=' (ecart NivJ - NivJ-1)*C'
			ilevm2=iecr
		elseif(clfcttv == 'F') then
			!
			! Ecart niveau JLEV - niveau 0
			!
			iecr=0
			do jlev=1,ilevm
				ipos=jlev-1-mod(jlev-1,imodv)+1
				! zvalsom: valeur du flux au sommet du domaine courant.
				if(ipos == jlev) zvalsom=zmoyz3(ipos)
				iecr=iecr+1
				zmoyz3(iecr)=zmoyz3(jlev)-zvalsom
				if(lldebug) write(78,*) 'zone vert F jlev=',jlev,' zmoyz3=',zmoyz3(jlev)
			enddo
			clouttv=' (ecart NivJ - Niv0)*C'
			ilevm2=iecr
		else
			!
			! Rien a faire
			!
			clouttv='ABSENCE'
			ilevm2=ilevm
		endif
		ilevm=ilevm2
		!
		! Multiplication par coef et echelle
		!
		zechelle=10.**real(iechlog)*zcoefddhi
		zcmu=zcoefmu*zechelle
		do jlev=1,ilevm
			zmoyz3(jlev)=zmoyz3(jlev)*zcmu
			if(lldebug) write(78,*) 'zone mult coef jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zcmu=',zcmu
		enddo
		!
		! Normalisation par VPP0 ou VPP1
		!
		if(clfctno == '0') then
			!
			! Normalisation par VPP0 (champ de masse instant initial).
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)/zpre0(jlev)
				if(lldebug) write(78,*) 'zone norm VPP0 jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zpre0=',zpre0(jlev)
			enddo
			cloutno='MASSE INITIALE'
		elseif(clfctno == '1') then
			!
			! Normalisation par VPP1 (champ de masse instant final).
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)/zpre1(jlev)
				if(lldebug) write(78,*) 'zone norm VPP1 jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zpre1=',zpre1(jlev)
			enddo
			cloutno='MASSE FINALE'
		elseif(clfctno == 'P') then
			!
			! Normalisation par PPP (champ de masse cumulee dans le temps).
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)/zprec(jlev)
				if(lldebug) write(78,*) 'zone norm PPP jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zprec=',zprec(jlev)
			enddo
			cloutno='MASSE CUMULEE'
		elseif(clfctno == 'M') then
			!
			! Normalisation par PPP/ECHEANCE  (champ de masse moyenne dans le temps)
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)/zprec(jlev)*zech
				if(lldebug) write(78,*) 'zone norm PPPech jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zprec=',zprec(jlev),' zech=',zech
			enddo
			cloutno='MASSE MOYENNE'
		elseif(clfctno == 'D') then
			!
			! On normalise par la duree du run.
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)/zech
				if(lldebug) write(78,*) 'zone norm ech jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zech=',zech
			enddo
			cloutno='DUREE RUN'
		elseif(clfctno == 'V') then
			!
			! On normalise par la duree du run (écarts de variables).
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)/zechdv
				if(lldebug) write(78,*) 'zone norm ech jlev=',jlev,' zmoyz3=',zmoyz3(jlev),' zechdv=',zechdv
			enddo
			cloutno='DUREE RUN variables'
		elseif(clfctno == 'X') then
			!
			! On normalise par le champ (PPP/t_tendances)/(-0.5*(Vxx0/VPP0+Vxx1/VPP1))
			!
			! Lecture de Vxx0.
			!
			write(cladcou,fmt='(3a)') 'V',clmnemo(2:3),'0'
			call lfalecr(iul1,cladcou,jpprod,zmoyz1,ilong,irep)
			!
			! Lecture de Vxx1.
			!
			write(cladcou,fmt='(3a)') 'V',clmnemo(2:3),'1'
			call lfalecr(iul1,cladcou,jpprod,zmoyz2,ilong,irep)
			!
			! Normalisation.
			!
			do jlev=1,ilevm
				zmoyz3(jlev)=zmoyz3(jlev)*(-0.5)*(zmoyz1(jlev)/zpre0(jlev)+zmoyz2(jlev)/zpre1(jlev))/(zprec(jlev)/zech)
			enddo
			if(lldebug) write(78,*) 'zone norm X'
			cloutno='-0.5*(Vxx0/VPP0+Vxx1/VPP1)'
		else
			!
			! Pas de normalisation.
			!
			cloutno='ABSENCE'
		endif
		!
		! --------------------------------------------------------------------------
		!
		! Cumul statistique.
		! On initialise a 0. les valeurs de cumul spatial
		!
		zsomx=0.
		zsomx2=0.
		zmax=-1.e20
		zmin=-zmax
		zsommas=0.
		if(ilevm == ilev*idom) then
			!
			! Le champ qu'on somme est sur les niveaux modele.
			! On va le sommer en 2D (vertical, horizontal)
			! en le ponderant par la masse.
			!
			zminmme(5)=0.
			itypmoy=1
			do jlev=1,ilevm
				zx=zmoyz3(jlev)
				if(clmnemo(4:4) == '0') then
					!
					! Le poids est la masse initiale.
					!
					zpoi=zpre0(jlev)
				elseif(clmnemo(4:4) == '1') then
					!
					! Le poids est la masse finale.
					!
					zpoi=zpre1(jlev)
				else
					!
					! Le poids est la masse cumulee.
					!
					zpoi=zprec(jlev)
				endif
				zsomx=zsomx+zx*zpoi
				zsomx2=zsomx2+zx*zx*zpoi
				zsommas=zsommas+zpoi
				zmax=max(zmax,zx)
				zmin=min(zmin,zx)
			enddo
		else
			!
			! Le champ qu'on somme est sur les inter-niveaux modele.
			! On va sommer en 1D (horizontal) sa valeur au sol.
			! Les sommations se font avec le meme poids tant
			! pour les bandes zonales (equisurfaces) que pour
			! les domaines limites.
			!
			zminmme(5)=1.
			itypmoy=2
			imodv=ilev+1
			do jlev=1,ilevm
				imod=mod(jlev,imodv)
				zx=zmoyz3(jlev)
				if(imod == 0) then
					zsomx=zsomx+zx
					zsomx2=zsomx2+zx*zx
					zsommas=zsommas+1.
				endif
				zmax=max(zmax,zx)
				zmin=min(zmin,zx)
			enddo
		endif
		!
		! --------------------------------------------------------------------------
		!
		! Ecriture des resultats et cumuls.
		!
		! Calcul des valeurs de moyenne, etc...
		!
		zmoy=zsomx/zsommas
		zect=sqrt(max(0.,zsomx2/zsommas &
& 		-(zsomx/zsommas)*(zsomx/zsommas)))
		!
		! Impression des resultats
		!
		if(lldebug) then
		write(iulm,*) '-------------------------------------------------'
		write(iulm,fmt=*   ) 'Fichier :    ',clficd(1:index(clficd,' '))
		write(iulm,fmt='(20a)') clfctct,clfct2c,clfcttv, &
& 		clfctno,clmnemo,clnom1,clnom2,cllegfi,clunite, &
& 		zcoefmu,iechlog
		write(iulm,fmt=*   ) 'Champ   :    ',cllegfi
		write(iulm,fmt=*   ) 'Unite   :    ',clunite
		write(iulm,fmt=*   ) 'Article1:    ',clnom1
		write(iulm,fmt=*   ) 'Article2:    ',clnom2
		write(iulm,fmt=*   ) 'Fct 2 champs : '//cloutfd
		write(iulm,fmt=*   ) 'Verticale    : '//clouttv
		write(iulm,fmt=*   ) 'Normalisation: '//cloutno
		write(iulm,fmt=*   ) 'Coef mul base: ',zcoefmu
		write(iulm,fmt=*   ) 'Coef mul util: ',zcoefddhi
		write(iulm,fmt=*   ) 'Echelle      : ',zechelle
		if(itypmoy == 1) then
			!
			! Moyenne ponderee par la masse.
			!
			write(iulm,fmt=*) 'Minimum       :    ',zmin
			write(iulm,fmt=*) 'Maximum       :    ',zmax
			write(iulm,fmt=*) 'Moyenne       :    ',zmoy
			write(iulm,fmt=*) 'Ecart-type    :    ',zect
		else
			!
			! Moyenne de surface.
			!
			write(iulm,fmt=*) 'Min           :    ',zmin
			write(iulm,fmt=*) 'Max           :    ',zmax
			write(iulm,fmt=*) 'Moy en surface:    ',zmoy
			write(iulm,fmt=*) 'EcT en surface:    ',zect
		endif
		endif
		!
		! Ecriture des donnees converties sur le lfa de sortie.
		!
		clnomafs='LISC-'//clmnemo
		if(cllislcc(ioklislc) /= ' ') then
			!
			! L'utilisateur a tapé dans le fichier liste
			! des champs à tracer un champ
			! de type "VUU0/mon vent zonal";
			! le nom en clair du champ
			! de la liste de conversion doit donc être
			! substitué par celui proposé par l'utilisateur.
			!
			cllisconv(ioklisconv)(44:103)=cllislcc(ioklislc)(1:60)
		endif
		call lfaecrc(iul3,clnomafs,cllisconv(ioklisconv),1)
		zminmme(1)=zmin
		zminmme(2)=zmax
		zminmme(3)=zmoy
		zminmme(4)=zect
		zminmme(6)=zechelle
		clnomafs='MINM-'//clmnemo
		call lfaecrr(iul3,clnomafs,zminmme,6)
		clnomafs='TRAC-'//clmnemo
		call lfaecrr(iul3,clnomafs,zmoyz3,ilevm)
	else
		!
		! On ne fait rien car on ne traite pas ici
		! les eventuels commentaires de la liste.
		!
	endif
  338 	continue
enddo
if(clconvs == 'OUI') then
	!
	!-------------------------------------------------
	! Traitement des champs au sol.
	!-------------------------------------------------
	!
	print*,'CHAMPS SOL'
	! On rend fatale toute erreur de lecture du fichier.
	!
	call lfaerf(iul1,.true.)
	!
	! Traitement des variables.
	!
	inomvs=idocfi(12) ! nombre de variables initiales ou finales.
	do jvar=0,1
		!
		! Lecture du champ de proportion de surface.
		!
		write(clsol,fmt='(a,i2.2,a,i1.1)') 'S',1,'_',jvar
		call lfalecr(iul1,clsol,idom,zpros,ilong,irep)
		!
		! Ecriture des min/max/moy et unite du champ.
		!
		call ecrm(iul3,iulm,lldebug,clsol,zpros,ilong,'SANS')
		do jchamp=2,inomvs
			write(clsol,fmt='(a,i2.2,a,i1.1)') 'S',jchamp,'_',jvar
			call lfalecr(iul1,clsol,idom,zsols,ilong,irep)
			if(ilong /= idom) then
				print*,'DDHI/ERREUR interne: ilong!...'
				stop ! abort
			endif
			if(clconvu == 'OUI') then
				!
				! Conversion vers unites en clair.
				!
				if(jchamp == 1) then
					zcoec=1.
					clunite='SANS'
				elseif(jchamp == 2) then
					!
					! Conversion vers degres K.
					!
					zcoec=1.e-5 ! valeur du hsol de la physique.
					clunite='K'
				elseif(jchamp == 3) then
					!
					! Conversion vers degres K.
					!
					zcoec=1.e-5 /5. ! valeur de hsol/rtiner de la physique.
					clunite='K'
				elseif(jchamp == 4.or.jchamp == 5 &
& 				.or.jchamp == 6) then
					zcoec=1.
					clunite='KG/M**2'
				else
					print*,'DDHI/ERREUR interne: jchamp!...'
					stop ! abort
				endif
				do jdom=1,idom
					if(zpros(jdom) /= 0) then
						zvc=zsols(jdom)*zcoec/zpros(jdom)
						if(llbil) write(iulb,'(a,1x,i5,a,i1,i5,3F20.10)') 'SOL',jdom,'  VARI' &
& 						,jvar,jchamp, zsols(jdom),zpros(jdom),zvc
						zsols(jdom)=zsols(jdom)*zcoec/zpros(jdom)
					else
						print*,'Domaine numero ',jdom,' de surface terrestre nulle!...'
					endif
				enddo
			else
				!
				! Pas de conversion.
				!
				clunite='SI'
			endif
			!
			! Ecriture des min/max/moy et unite du champ.
			!
			call ecrm(iul3,iulm,lldebug,clsol,zsols,idom,clunite)
		enddo
	enddo
	!
	! Traitement des flux.
	!
	inomvs=idocfi(14) ! nombre de variables initiales ou finales.
	do jchamp=1,inomvs
		write(clsol,fmt='(a,i2.2)') 'G',jchamp
		call lfalecr(iul1,clsol,idom,zsols,ilong,irep)
		if(ilong /= idom) then
			print*,'DDHI/ERREUR interne: ilong!...'
			stop ! abort
		endif
		if(clconvu == 'OUI') then
			!
			! Conversion vers unites en clair.
			!
			do jdom=1,idom
				if(zpros(jdom) /= 0) then
					zvc=zsols(jdom)/zech/zpros(jdom)
					if(llbil) write(iulb,'(a,1x,i5,a,i5,3F20.10)') 'SOL ',jdom,'  FLUX' &
& 					,jchamp, zsols(jdom),zpros(jdom),zvc
					zsols(jdom)=zsols(jdom)/zech/zpros(jdom)
				else
					print*,'Domaine numero ',jdom,' de surface terrestre nulle!...'
				endif
			enddo
			if(jchamp <= 7) then
				clunite='W/M**2'
			elseif(jchamp <= 17) then
				clunite='KG/M**2/S'
			else
				print*,'DDHI/ERREUR interne: champf!...'
				stop ! abort
			endif
		else
			clunite='SI'
		endif
		call ecrm(iul3,iulm,lldebug,clsol,zsols,idom,clunite)
	enddo
	!
	!-------------------------------------------------
	! L'utilisateur a demandé d'interpréter les champs libres (vent à 10m, etc...).
	!-------------------------------------------------
	!
	print*,'CHAMPS LIBRES'
	!
	! Traitement des variables.
	!
	do jvar=1,idocfi(16) ! idocfi(16): nombre de variables type "champs libres".
		!
		! Lecture du champ libre.
		!
		write(clchal,fmt='(a,i2.2)') 'SVGFS',jvar
		call lfalecr(iul1,clchal,idom,zpros,ilong,irep)
		!
		! Ecriture des min/max/moy et unite du champ.
		!
		call ecrm(iul3,iulm,lldebug,clchal,zpros,idom,'???')
	enddo
	!
	! Traitement des flux.
	!
	do jvar=1,idocfi(17) ! idocfi(17): nombre de variables type "flux libres".
		!
		! Lecture du champ libre.
		!
		write(clchal,fmt='(a,i2.2)') 'SFGFS',jvar
		call lfalecr(iul1,clchal,idom,zpros,ilong,irep)
		!
		! Ecriture des min/max/moy et unite du champ.
		!
		call ecrm(iul3,iulm,lldebug,clchal,zpros,idom,'???')
	enddo
endif
if(lldebug) close(iulm)
!
! Fermeture du fichier DDH d'entree
!
call lfafer(iul1)
!
! Appel a l'ecriture finale.
!
!
! Initialisation.
!
print*,'----------------------'
print*,'---DDHI-COORDONNEES---'
print*,'----------------------'
if(llbil) print*,'Mode bilan en cours...'
!
! Unites logiques.
!
iulsor=5
!
! Fermeture du lfa intermediaire.
!
call lfafer(iul3)
iulent=iul3
call lfaouv(iulent,'.ddhi.tmp','R')
iultit=7
!
! Etablissement du niveau "bavard" de messagerie (cas de debug).
!
if(lldebug) call lfames(iulent,2)
!
! Articles de documentation.
!
call lfalecc(iulent,'CONVERSION EFFECTUEE',1,clconv,ilong,irep)
call lfalecc(iulent,'INDICE EXPERIENCE',1,clnamx,ilong,irep)
ilnamx=len_trim(clnamx)
call lfaleci(iulent,'DATE',11,idatef,ilong,irep)
call lfaleci(iulent,'TYPE DE FICHIER',1,itype,igol,irep)
call lfaleci(iulent,'NOMBRE DE NIVEAUX VERTICAUX',1,ilev,igol,irep)
call lfaleci(iulent,'NOMBRE DE DOMAINES',1,idom,igol,irep)
imaxv=ilev*idom
imaxf=(ilev+1)*idom
call lfalecr(iulent,'ECHEANCE',1,zech,igol,irep)
!
! Documentation des domaines.
!
do jdom=1,idom
	write(cladcou,fmt='(A4,I3.3)') 'DOCD',jdom
	call lfalecr(iulent,cladcou,jpdoc,zdocd,ilong,irep)
	do jdoc=1,jpdoc
		zdocdf(jdoc,jdom)=zdocd(jdoc)
	enddo
enddo
!
! Traitement d'un problème historique:
! le code de ddht opérationnel n'écrivant
! que des 0 dans l'article DOCD des fichiers de sortie,
! on recrée ici l'information de façon approchée
! pour les fichiers zonaux. Ces fichiers "buggés"
! restent ainsi lisibles par ddhi.
!
iokdoc=0
if(itype == 6) then
	!
	! Fichier zonal.
	!
	do jdom=1,idom
		if(zdocdf(4,jdom) /= 0.) iokdoc=1
	enddo
	if(iokdoc == 0) then
		!
		! On est en présence d'un fichier de DDH zonaux
		! dont tous les sinus de latitudes sont nuls.
		! Ce fichier de DDH est "buggé"!...
		!
		print*,'DDHI/ATTENTION: fichier zonal d''article DOCD nul!...'
		!
		! On initialise les sinus des latitudes.
		!
		do jdom=1,idom
			zdocdf(4,jdom)=1.-(real(jdom)-0.5)*2./real(idom)
		enddo
	endif
endif
!
!-------------------------------------------------
! Impression de ps et de Z500.
!-------------------------------------------------
!
llps=.false.
if(llps) then
	call ps_et_z500(zcoop1f,zcooz1v,zcoop1v &
	& ,zcooz0v,zcoop0v &
	& ,ilev,idom,zdocdf,clfics)
endif
!
! Lecture des coordonnees verticales.
!
! On veut une coordonnee pression.
!
call lfalecr(iulent,'COOR-P0V',imaxv,zcoop0vu,ilongv,irep)
call lfalecr(iulent,'COOR-P1V',imaxv,zcoop1vu,ilongv,irep)
call lfalecr(iulent,'COOR-PCV',imaxv,zcoopcvu,ilongv,irep)
call lfalecr(iulent,'COOR-P0F',imaxf,zcoop0fu,ilongf,irep)
call lfalecr(iulent,'COOR-P1F',imaxf,zcoop1fu,ilongf,irep)
call lfalecr(iulent,'COOR-PCF',imaxf,zcoopcfu,ilongf,irep)
! Pour le tracé on veut p croissant vers le haut!...
do jb=1,ilongv
	zcoop0vu(jb)=-zcoop0vu(jb)
	zcoop1vu(jb)=-zcoop1vu(jb)
	zcoopcvu(jb)=-zcoopcvu(jb)
enddo
do jb=1,ilongf
	zcoop0fu(jb)=-zcoop0fu(jb)
	zcoop1fu(jb)=-zcoop1fu(jb)
	zcoopcfu(jb)=-zcoopcfu(jb)
enddo
!
! On veut une coordonnee Z.
!
call lfalecr(iulent,'COOR-Z0V',imaxv,zcooz0vu,ilongv,irep)
call lfalecr(iulent,'COOR-Z1V',imaxv,zcooz1vu,ilongv,irep)
call lfalecr(iulent,'COOR-ZCV',imaxv,zcoozcvu,ilongv,irep)
call lfalecr(iulent,'COOR-Z0F',imaxf,zcooz0fu,ilongf,irep)
call lfalecr(iulent,'COOR-Z1F',imaxf,zcooz1fu,ilongf,irep)
call lfalecr(iulent,'COOR-ZCF',imaxf,zcoozcfu,ilongf,irep)
!
! On veut une coordonnee niveaux.
!
call lfalecr(iulent,'COOR-N0V',imaxv,zcoon0vu,ilongv,irep)
call lfalecr(iulent,'COOR-N1V',imaxv,zcoon1vu,ilongv,irep)
call lfalecr(iulent,'COOR-NCV',imaxv,zcooncvu,ilongv,irep)
call lfalecr(iulent,'COOR-N0F',imaxf,zcoon0fu,ilongf,irep)
call lfalecr(iulent,'COOR-N1F',imaxf,zcoon1fu,ilongf,irep)
call lfalecr(iulent,'COOR-NCF',imaxf,zcooncfu,ilongf,irep)
! Pour le tracé on veut n croissant vers le haut!...
do jb=1,ilongv
	zcoon0vu(jb)=-zcoon0vu(jb)
	zcoon1vu(jb)=-zcoon1vu(jb)
	zcooncvu(jb)=-zcooncvu(jb)
enddo
do jb=1,ilongf
	zcoon0fu(jb)=-zcoon0fu(jb)
	zcoon1fu(jb)=-zcoon1fu(jb)
	zcooncfu(jb)=-zcooncfu(jb)
enddo
!
! Liste des articles du fichier.
!
call lfalaft(iulent,clart,jpnomct,ilart)
!
! Boucle sur les articles du fichier.
!
do jart=1,ilart
	clnoma=clart(jart) ! nom d'article rencontre.
	if(clnoma(1:5) == 'LISC-'.and.clopt(1:ilopt) == 'ddhlfa2dd') then
		!
		! Il faut generer le fichier de commande
		! a uniras.
		! Lecture de la ligne de liste_conversion
		! relative au champ.
		!
		call lfalecc(iulent,clnoma,1,clnomat,ilong,irep)
		cl3=clnomat(44:103) ! nom en clair du champ.
		il3=len_trim(cl3)
		if(clconv(1:3) == 'OUI') then
			clunit=clnomat(104:118)
			read(clnomat(137:139),fmt='(i3)') iechlog
		else
			clunit='SI'
			iechlog=0
		endif
	elseif(clnoma(1:5) == 'MINM-'.and.clopt(1:ilopt) == 'ddhlfa2dd') then
		!
		! Il faut generer le fichier de commande
		! a uniras.
		! Ecriture des extremes du champ.
		!
		call lfalecr(iulent,clnoma,6,zminmme,ilong,irep)
		zechelle=zminmme(6)
		call unech(clunit,zechelle,clunit,ilunit)
		zrcm=sqrt(max(0.,zminmme(4)*zminmme(4)+zminmme(3)*zminmme(3)))
		write(clmin,fmt='(g16.7)') zminmme(1) ; ilmin=len_trim(clmin)
		write(clmax,fmt='(g16.7)') zminmme(2) ; ilmax=len_trim(clmax)
		write(clmoy,fmt='(g16.7)') zminmme(3) ; ilmoy=len_trim(clmoy)
		write(clect,fmt='(g16.7)') zminmme(4) ; ilect=len_trim(clect)
		write(clrcm,fmt='(g16.7)') zrcm ; ilrcm=len_trim(clrcm)
	elseif(clnoma(1:5) == 'TRAC-') then
		!
		! Lecture du champ sur le lfa.
		!
		call lfalecr(iulent,clnoma,jpprod,zchacf,itaille,irep)
		!
		! Fichier XYZ de sortie.
		!
		if(.not.llbil) then
			write(clsord,fmt='(4a)') clfics(1:index(clfics,' ')-1),'.',clnoma(6:index(clnoma,' ')-1),'.dta'
			print*,clsord(1:index(clsord,' ')-1)
			open(iulsor,file=clsord)
		endif
		if(itaille == ilev*idom) then
			!
			! Champ de taille verticale ilev.
			!
			do jb=1,itaille
				!
				! Recherche des coordonnees eventuelles.
				!
				icoo=0
				do jcoo=1,jpcoo
					ilcoo=len_trim(clcoo(jcoo))
					if(clcoo(jcoo)(1:ilcoo) == 'VP') then
						!
						! Coordonnee verticale pression.
						!
						icoo=icoo+1
						if(clnoma(6:6) == 'T'.or.clnoma(6:6) == 'P') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoopcvu(jb)
						elseif(clnoma(6:6) == 'F') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoopcvu(jb)
						elseif(clnoma(9:9) == '0') then
							!
							! Coordonnee vert.: masse initiale.
							!
							zcoo(icoo)=zcoop0vu(jb)
						elseif(clnoma(9:9) == '1') then
							!
							! Coordonnee vert.: masse finale.
							!
							zcoo(icoo)=zcoop1vu(jb)
						elseif(clnoma(9:9) == 'D'.or.clnoma(9:9) == 'M'.or.clnoma(9:9) == 'F') then
							!
							! Coordonnee vert.: masse moyenne.
							!
							zcoo(icoo)=zcoopcvu(jb)
						else
							print*,'ERREUR: type non prevu 1!...'
							print*,clnoma
							stop ! abort
						endif
					elseif(clcoo(jcoo)(1:ilcoo) == 'VZ') then
						!
						! Coordonnee verticale z.
						!
						icoo=icoo+1
						if(clnoma(6:6) == 'T'.or.clnoma(6:6) == 'P') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoozcvu(jb)
						elseif(clnoma(6:6) == 'F') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoozcvu(jb)
						elseif(clnoma(9:9) == '0') then
							!
							! Coordonnee vert.: masse initiale.
							!
							zcoo(icoo)=zcooz0vu(jb)
						elseif(clnoma(9:9) == '1') then
							!
							! Coordonnee vert.: masse finale.
							!
							zcoo(icoo)=zcooz1vu(jb)
						elseif(clnoma(9:9) == 'D'.or.clnoma(9:9) == 'M'.or.clnoma(9:9) == 'F') then
							!
							! Coordonnee vert.: masse moyenne.
							!
							zcoo(icoo)=zcoozcvu(jb)
						else
							print*,'ERREUR: type non prevu 2!...'
							print*,clnoma
							stop ! abort
						endif
					elseif(clcoo(jcoo)(1:ilcoo) == 'VN') then
						!
						! Coordonnee verticale niveaux.
						!
						icoo=icoo+1
						if(clnoma(6:6) == 'T'.or.clnoma(6:6) == 'P') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcooncvu(jb)
						elseif(clnoma(6:6) == 'F') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcooncvu(jb)
						elseif(clnoma(9:9) == '0') then
							!
							! Coordonnee vert.: masse initiale.
							!
							zcoo(icoo)=zcoon0vu(jb)
						elseif(clnoma(9:9) == '1') then
							!
							! Coordonnee vert.: masse finale.
							!
							zcoo(icoo)=zcoon1vu(jb)
						elseif(clnoma(9:9) == 'D'.or.clnoma(9:9) == 'M'.or.clnoma(9:9) == 'F') then
							!
							! Coordonnee vert.: masse moyenne.
							!
							zcoo(icoo)=zcooncvu(jb)
						else
							print*,'ERREUR: type non prevu 3!...'
							print*,clnoma
							stop ! abort
						endif
					elseif(clcoo(jcoo)(1:1) == 'H') then
						!
						! Coordonnees horizontales.
						!
						icoo=icoo+1
						idoml=(jb-1)/ilev+1
						call cooxd(clcoo(jcoo)(2:),zdocdf,idoml,zcoo(icoo))
					elseif(clcoo(jcoo)(1:1) == 'T') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=zech/zcoet(jcoo)
					elseif(clcoo(jcoo)(1:2) == 'BA') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=real(idatef(1))+real(idatef(2)-1)/12.+real(idatef(3)-1)/365.2425 &
						& +real(idatef(4))/8765.82+real(idatef(5))/525949.2
					elseif(clcoo(jcoo)(1:1) == 'B') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=zecart
					endif
				enddo
				if(llbil) then
					call sorfb(iulb,zcoo(1),zcoo(2),clnoma(6:),zchacf(jb))
				else
					if(clconvu /= 'SOL'.and.clconvu /= 'SOM') then
						llsorfdta=.true.
					elseif(mod(jb-1,ilev) == 0.and.clconvu == 'SOM') then
						llsorfdta=.true.
					elseif(mod(jb,ilev) == 0.and.clconvu == 'SOL') then
						llsorfdta=.true.
					else
						llsorfdta=.false.
					endif
					if(llsorfdta) call sorfdta(zcoo,icoo,zchacf(jb),iulsor)
				endif
			enddo
		else
			!
			! Champ de taille verticale ilev+1.
			!
			do jb=1,itaille
				!
				! Recherche des coordonnees eventuelles.
				!
				icoo=0
				do jcoo=1,jpcoo
					ilcoo=len_trim(clcoo(jcoo))
					if(clcoo(jcoo)(1:ilcoo) == 'VP') then
						!
						! Coordonnee verticale pression.
						!
						icoo=icoo+1
						if(clnoma(6:6) == 'T'.or.clnoma(6:6) == 'P') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoopcfu(jb)
						elseif(clnoma(6:6) == 'F') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoopcfu(jb)
						elseif(clnoma(9:9) == '0') then
							!
							! Coordonnee vert.: masse initiale.
							!
							zcoo(icoo)=zcoop0fu(jb)
						elseif(clnoma(9:9) == '1') then
							!
							! Coordonnee vert.: masse finale.
							!
							zcoo(icoo)=zcoop1fu(jb)
						else
							print*,'ERREUR: type non prevu 4!...'
							print*,clnoma
							stop ! abort
						endif
					elseif(clcoo(jcoo)(1:ilcoo) == 'VZ') then
						!
						! Coordonnee verticale z.
						!
						icoo=icoo+1
						if(clnoma(6:6) == 'T'.or.clnoma(6:6) == 'P') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoozcfu(jb)
						elseif(clnoma(6:6) == 'F') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcoozcfu(jb)
						elseif(clnoma(9:9) == '0') then
							!
							! Coordonnee vert.: masse initiale.
							!
							zcoo(icoo)=zcooz0fu(jb)
						elseif(clnoma(9:9) == '1') then
							!
							! Coordonnee vert.: masse finale.
							!
							zcoo(icoo)=zcooz1fu(jb)
						else
							print*,'ERREUR: type non prevu 5!...'
							print*,clnoma
							stop ! abort
						endif
					elseif(clcoo(jcoo)(1:ilcoo) == 'VN') then
						!
						! Coordonnee verticale niveaux.
						!
						icoo=icoo+1
						if(clnoma(6:6) == 'T'.or.clnoma(6:6) == 'P') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcooncfu(jb)
						elseif(clnoma(6:6) == 'F') then
							!
							! Coordonnee vert.: masse cumulee.
							!
							zcoo(icoo)=zcooncfu(jb)
						elseif(clnoma(9:9) == '0') then
							!
							! Coordonnee vert.: masse initiale.
							!
							zcoo(icoo)=zcoon0fu(jb)
						elseif(clnoma(9:9) == '1') then
							!
							! Coordonnee vert.: masse finale.
							!
							zcoo(icoo)=zcoon1fu(jb)
						else
							print*,'ERREUR: type non prevu 6!...'
							print*,clnoma
							stop ! abort
						endif
					elseif(clcoo(jcoo)(1:1) == 'H') then
						!
						! Coordonnees horizontales.
						!
						icoo=icoo+1
						idoml=(jb-1)/(ilev+1)+1
						call cooxd(clcoo(jcoo)(2:),zdocdf,idoml,zcoo(icoo))
					elseif(clcoo(jcoo)(1:1) == 'T') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=zech/zcoet(jcoo)
					elseif(clcoo(jcoo)(1:2) == 'BA') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=real(idatef(1))+real(idatef(2)-1)/12.+real(idatef(3)-1)/365.2425
					elseif(clcoo(jcoo)(1:1) == 'B') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=zecart
					endif
				enddo
				if(llbil) then
					call sorfb(iulb,zcoo(1),zcoo(2),clnoma(6:),zchacf(jb))
				else
					if(clconvu /= 'SOL'.and.clconvu /= 'SOM') then
						llsorfdta=.true.
					elseif(mod(jb-1,ilev+1) == 0.and.clconvu == 'SOM') then
						llsorfdta=.true.
					elseif(mod(jb,ilev+1) == 0.and.clconvu == 'SOL') then
						llsorfdta=.true.
					else
						llsorfdta=.false.
					endif
					if(llsorfdta) call sorfdta(zcoo,icoo,zchacf(jb),iulsor)
				endif
			enddo
		endif
		if(.not.llbil) close(iulsor)
		if(clopt(1:ilopt) == 'ddhlfa2dd'.and..not.llbil) then
			!
			! Preparation des titres globaux des figures.
			!
			write(clsor,fmt='(4a)') clfics(1:index(clfics,' ')-1),'.',clnoma(6:index(clnoma,' ')-1),'.doc'
			print*,clsor(1:index(clsor,' ')-1)
			open(iultit,file=clsor)
			!
			! cl2: C323 - BASE 1994  9 12  0 - ECH 10 J - 24 niv. - 20 b. zon.
			!
			if(icoo == 2) then
				!
				! La valeur à tracer est associée à une coordonnée 2D.
				!
				if(clcoo(1)(1:ilcoo1) == 'HLON'.and.clcoo(2)(1:ilcoo2) == 'HLAT') then
					!
					! Coordonnée lon-lat.
					!
					if(.not.llaqua) then
						!
						! Mode normal. Tracé avec contours de continents.
						!
						write(iultit,fmt='(2a)') '#FORMAT=LLV'
					else
						!
						! Mode aquaplanète. Tracé sans contours de continents.
						!
						write(iultit,fmt='(2a)') '#FORMAT=XYV'
					endif
					iintx=nint(1.5*sqrt(real(idom)))
					iintx=max(iintx,100)
					iinty=iintx
					write(iultit,fmt='(a,2i5)') '#INTERPOLE=',iintx,iinty
				else
					!
					! Coordonnée autre que lon-lat.
					!
					write(iultit,fmt='(2a)') '#FORMAT=XYV'
					write(iultit,fmt='(a,2i5)') '#INTERPOLE=',iintx,iinty
				endif
				!
				! On met des légendes en clair.
				!
				call legc(clcoo(1),clleg,illeg)
				write(iultit,fmt='(2a)') '#LEGENDE_X=',clleg(1:illeg)
				if(clcoo(1) == 'VZ') write(iultit,fmt='(a)') '#X_MAX_LIMIT=12.'
				call legc(clcoo(2),clleg,illeg)
				write(iultit,fmt='(2a)') '#LEGENDE_Y=',clleg(1:illeg)
				if(clcoo(2) == 'VZ') write(iultit,fmt='(a)') '#Y_MAX_LIMIT=12.'
			elseif(icoo == 1) then
				!
				! La valeur à tracer est associée à une coordonnée 1D.
				!
				!
				!-------------------------------------------------
				! Tracés X-valeur ou Y-valeur?
				!-------------------------------------------------
				!
				if(clcoo(1)(1:1) == 'V') then
					write(iultit,fmt='(2a)') '#FORMAT=YV'
					!
					! On met des légendes en clair.
					!
					call legc(clcoo(2),clleg,illeg)
					write(iultit,fmt='(2a)') '#LEGENDE_X=',clleg(1:illeg)
					if(clcoo(2) == 'VZ') write(iultit,fmt='(a)') '#X_MAX_LIMIT=12.'
					call legc(clcoo(1),clleg,illeg)
					write(iultit,fmt='(2a)') '#LEGENDE_Y=',clleg(1:illeg)
					if(clcoo(1) == 'VZ') write(iultit,fmt='(a)') '#Y_MAX_LIMIT=12.'
				else
					write(iultit,fmt='(2a)') '#FORMAT=XV'
					!
					! On met des légendes en clair.
					!
					call legc(clcoo(1),clleg,illeg)
					write(iultit,fmt='(2a)') '#LEGENDE_X=',clleg(1:illeg)
					if(clcoo(1) == 'VZ') write(iultit,fmt='(a)') '#X_MAX_LIMIT=12.'
					call legc(clcoo(2),clleg,illeg)
					write(iultit,fmt='(2a)') '#LEGENDE_Y=',clleg(1:illeg)
					if(clcoo(2) == 'VZ') write(iultit,fmt='(a)') '#Y_MAX_LIMIT=12.'
				endif
				!
				!-------------------------------------------------
				! Pour les monocourbes on met 0 pour axe de référence.
				! Ceci est utile par exemple pour VxxM, VxxF, etc...
				! C'est par contre peu adapté à des champs
				! tel VCT0 (température absolue).
				! On pourra un jour raffiner en testant la mnémonique 
				! "M ou F" versus "0 ou 1" par exemple.
				!-------------------------------------------------
				!
				write(iultit,fmt='(2a)') '#VREF=0.'
			else
				!
				! La valeur à tracer est associée à une coordonnée ni 1D ni 2D.
				! On met une en-tête au fichier ".doc", histoire de mettre
				! quelque chose, car ce cas n'est pas prévu dans la norme "dd".
				!
				write(iultit,fmt='(2a)') '#FORMAT=XYV'
				write(iultit,fmt='(a,2i5)') '#INTERPOLE=',iintx,iinty
				!
				! On met des légendes en clair.
				!
				call legc(clcoo(1),clleg,illeg)
				write(iultit,fmt='(2a)') '#LEGENDE_X=',clleg(1:illeg)
				if(clcoo(1) == 'VZ') write(iultit,fmt='(a)') '#X_MAX_LIMIT=12.'
				call legc(clcoo(2),clleg,illeg)
				write(iultit,fmt='(2a)') '#LEGENDE_Y=',clleg(1:illeg)
				if(clcoo(2) == 'VZ') write(iultit,fmt='(a)') '#Y_MAX_LIMIT=12.'
			endif
			write(iultit,fmt='(9a)') '#FICHIER=',clsord(1:len_trim(clsord))
			!
			! Echéance.
			!
			if(zech >= 259200.) then
				! Cas de runs de plus de 3 jours >> commentaire en jours
				zecho=zech/86400.
				clzue=' J'
			else
				! Cas de runs de moins de 3 jours >> commentaire en heures
				zecho=zech/3600.
				clzue=' H'
			endif
			!
			! Affichage de l'echeance avec deux chiffres apres la virgule.
			! Si l'echeance est voisine d'un entier a mieux que 10**-5 pres,
			! on l'affiche au format entier.
			!
			call reecar(zecho,2,2,clze,ilze)
			clechea=clze(1:ilze)//clzue
			ilechea=len_trim(clechea)
			write(iultit,fmt='(a,i4,4(a,i2.2),2a)') '#DATE=BASE ',idatef(1),'-',idatef(2) &
& 			,'-',idatef(3),' ',idatef(4),':',idatef(5),' - ECH ',clechea(1:ilechea)
			write(iultit,fmt='(2a)') '#TITRE=',cl3(1:il3)
			ilunit=len_trim(clunit)
			if(zcoefddhi == 1.) then
				write(iultit,fmt='(2a)') '#UNITE=',clunit(1:ilunit)
			else
				write(iultit,fmt='(2a)') '#UNITE='
			endif
			ilficd=len_trim(clficd)
			write(iultit,fmt='(4a)') '#ORIGINE=',clnamx(1:ilnamx),' : ',clficd(1:ilficd)
			write(iultit,fmt='(4a)') '#MIN=',clmin(1:ilmin)
			write(iultit,fmt='(4a)') '#MAX=',clmax(1:ilmax)
			write(iultit,fmt='(4a)') '#MOY=',clmoy(1:ilmoy)
			write(iultit,fmt='(4a)') '#ECT=',clect(1:ilect)
			write(iultit,fmt='(4a)') '#RCM=',clrcm(1:ilrcm)
			write(iultit,fmt='(4a)') '#0PF'
			if(itype == 1) then
				write(cl1,fmt='(i2,a,i3,a)')ilev,'Niv, ',idom,'Dom.'
			elseif(itype == 5) then
				write(cl1,fmt='(i2,a)')ilev,'Niv, Global.'
			elseif(itype == 6) then
				write(cl1,fmt='(i2,a,i3,a)')ilev,'Niv, ',idom,' B. Zon.'
			else
				print*,'DDHU/ERREUR interne itype!...'
				stop ! abort
			endif
			il1=len_trim(cl1)
			write(iultit,fmt='(2a)') '#GRILLE=',cl1(1:il1)
		endif
	elseif(clnoma(1:9) == 'SOL-TRAC-') then
		!
		! Lecture du champ sur le lfa.
		!
		call lfalecr(iulent,clnoma,jpprod,zchacf,itaille,irep)
		if(itaille /= idom) then
			print*,'DDHI/ERREUR interne: idom!...'
			stop ! abort
		endif
		!
		! Fichier XYZ de sortie.
		!
		write(clsord,fmt='(4a)') clfics(1:index(clfics,' ')-1),'.',clnoma(10:index(clnoma,' ')-1),'.dta'
		if(.not.llbil) then
			print*,clsord(1:index(clsord,' ')-1)
			open(iulsor,file=clsord)
			do jdom=1,idom
				!
				! Recherche des coordonnees eventuelles.
				!
				icoo=0
				do jcoo=1,jpcoo
					ilcoo=len_trim(clcoo(jcoo))
					if(clcoo(jcoo)(1:1) == 'H') then
						!
						! Coordonnees horizontales.
						!
						icoo=icoo+1
						call cooxd(clcoo(jcoo)(2:),zdocdf,jdom,zcoo(icoo))
					elseif(clcoo(jcoo)(1:1) == 'T') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=zech/zcoet(jcoo)
					elseif(clcoo(jcoo)(1:2) == 'BA') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=real(idatef(1))+real(idatef(2)-1)/12.+real(idatef(3)-1)/365.2425
					elseif(clcoo(jcoo)(1:1) == 'B') then
						!
						! Coordonnees temporelles.
						!
						icoo=icoo+1
						zcoo(icoo)=zecart
					endif
				enddo
				call sorfdta(zcoo,icoo,zchacf(jdom),iulsor)
			enddo
			close(iulsor)
		endif
	endif
enddo
  200 continue
!
! Fermeture du fichier DDH d'entree
!
call lfafer(iulent)
!
! Fermeture du fichier-bilan.
!
if(llbil) then
	close(iulb)
	ilfics=len_trim(clfics)
	!
	! On effectue un appel systeme a seule fin de trier
	! le fichier clfics par domaines et niveaux
	! (il est actuellement trie par champs).
	!
	write(clsyst,*) 'sort ',clfics(1:ilfics),' > tmp ; mv tmp ',clfics(1:ilfics)
	iresul=system(clsyst)
	if(iresul /= 0) write(*,fmt=*) clsyst(1:len_trim(clsyst)),': system error number ',iresul
	print*,'Bilan porte sur le fichier ',clfics(1:ilfics)
endif
end
