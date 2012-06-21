!OPTIONS NODOUBLE
program ddhr
! --------------------------------------------------------------------------
! **** *DDHR* Renseignements sur le type de fichier de DDH.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 92-03-01, J.M. Piriou.
!
! Modifications:
! --------------
! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
! 94-10-27, J.M. Piriou: adaptation au calcul sur lfa.
!
! --------------------------------------------------------------------------
implicit character*240 (c)
implicit logical (l)
#include"ddhpar.h"
#include"ddht_yom_ent.h"
character*200 clnamx
character*200 clficddh(jparg) ! nom des fichiers de DDH d'entrée.
integer idatef(11)
integer idocfi(17)
real zdocd(11)
real zvpp0(jpprod)
real zpres(jplev)
iarg=iargc() ! nombre d'arguments.
if(iarg.eq.0) then
	! L'utilisateur n'a tape aucun argument.
	write(*,fmt='(a)') ' '
	write(*,fmt='(a)') 'Renseignements sur un(plusieurs) fichier(s) de DDH-LFA.'
	write(*,fmt='(a)') ' '
	write(*,fmt='(a)') 'Utilisation: ddhr [-i] [-b] [-bq] [-bm] [-bj] [-be] [-ech2] [-e] [-es] [-eh] [-ep] [-d] [-dc] [-ddd] [-n] [-nnn] [-g] F1 [F2 ... Fn]'
	write(*,fmt='(a)') ' '
	write(*,fmt='(a)') 'avec'
	write(*,fmt='(a)') '	F1 [F2 ... Fn] nom du(des) fichier(s) de DDH.'
	write(*,fmt='(a)') '	-i sortie de l''indice de l''expérience du fichier (4 caractères).'
	write(*,fmt='(a)') '	-b sortie de la base du fichier au format AAAA-MM-QQ-HH:MM.'
	write(*,fmt='(a)') '	-bs sortie de la base du fichier au format AAAAMMQQ.'
	write(*,fmt='(a)') '	-bq sortie de la base du fichier, donnée par son quantième de l''année.'
	write(*,fmt='(a)') '	-bm sortie de la base du fichier, donnée par son mois réel: MM+(QQ-1)/31.'
	write(*,fmt='(a)') '	-be sortie de la base et de l''échéance du fichier.'
	write(*,fmt='(a)') '	-bjAAAAMMQQ sortie de la base en jours depuis une date donnée.'
	write(*,fmt='(a)') '	    La date est alors à fournir au format AAAAMMQQ ci-dessus.'
	write(*,fmt='(a)') '	-ech2 si on veut que la base utilisée ci-dessus soit celle "moyenne" de la prévision,'
	write(*,fmt='(a)') '	      i.e. base+(échéance du fichier)/2.'
	write(*,fmt='(a)') '	-e sortie de l''échéance du fichier en jours en mode texte.'
	write(*,fmt='(a)') '	-es sortie de l''échéance du fichier en secondes.'
	write(*,fmt='(a)') '	-ep sortie de l''échéance du fichier en pas de temps.'
	write(*,fmt='(a)') '	-eh sortie de l''échéance du fichier en heures,'
	write(*,fmt='(a)') '	    arrondie à l''entier le plus proche.'
	write(*,fmt='(a)') '	-d   domaines: sortie de leur nombre.'
	write(*,fmt='(a)') '	-dc  domaines: renseignements en clair sur chacun.'
	write(*,fmt='(a)') '	-ddd domaines: tracé de ces domaines sur fichier type "dd".'
	write(*,fmt='(a)') '	-n sortie du nombre de niveaux du fichier.'
	write(*,fmt='(a)') '	-nnn sortie de la courbe p=f(niveaux) en moyenne sur tous les domaines.'
	write(*,fmt='(a)') '	-g grille (i.e. domaines + niveaux) du fichier.'
	write(*,fmt='(a)') '	-type: fournit lfa sur output standard si le fichier est lfa, NON_lfa sinon.'
	stop
endif
!
! Initialisation par défaut.
!
lli=.false.
llb=.false.
llbs=.false.
llbq=.false.
llbm=.false.
llbj=.false.
llbe=.false.
llech2=.false.
lle=.false.
lles=.false.
llep=.false.
lleh=.false.
lld=.false.
lldc=.false.
llddd=.false.
lln=.false.
llnnn=.false.
llg=.false.
lltype=.false.
lltout=.true.
clnfe='DZ.lfa'
ificddh=0 ! nombre de fichiers de DDH à traiter.
!
! Obtention des parametres d'entree par ligne de commande.
!
ierr=0
do jarg=1,iarg
	clarg=' '
	call getargp(jarg,clarg)
	call lonc(clarg,ilarg)
	if(clarg(1:ilarg).eq.'-i') then
		lli=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-b') then
		llb=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-bs') then
		llbs=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-bq') then
		llbq=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-bm') then
		llbm=.true.
		lltout=.false.
	elseif(clarg(1:3).eq.'-bj') then
		llbj=.true.
		read(clarg,fmt='(3x,i8)') idatebj
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-be') then
		llbe=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-ech2') then
		llech2=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-e') then
		lle=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-es') then
		lles=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-ep') then
		llep=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-eh') then
		lleh=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-d') then
		lld=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-dc') then
		lldc=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-ddd') then
		llddd=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-n') then
		lln=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-nnn') then
		llnnn=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-g') then
		llg=.true.
		lltout=.false.
	elseif(clarg(1:ilarg).eq.'-type') then
		lltype=.true.
		lltout=.false.
	else
		!
		!-------------------------------------------------
		! L'argument est un nom de fichier de DDH.
		!-------------------------------------------------
		!
		ificddh=ificddh+1
		if(ificddh.gt.jparg) then
			!
			! On va déborder physiquement le tableau clficddh.
			!
			print*,'DDHR/ERREUR: trop de fichiers d''entrée.'
			print*,'Recompiler avec une valeur plus grande de jparg!...'
			print*,jparg
			stop 'call abort'
		endif
		clficddh(ificddh)=clarg(1:ilarg)
	endif
enddo
!
! -------------------------------------------------
! Boucle sur les ificddh fichiers de DDH à traiter.
! -------------------------------------------------
!
do jficddh=1,ificddh
	clnfe=clficddh(jficddh)
	if(lltout) then
		print*,'------------------------------------------------------'
		print*,'Fichier ',clnfe(1:index(clnfe,' ')-1)
	endif
	!
	! --------------------------------------------------------------------------
	! **   Ouverture.
	!
	iulent=14
	if(lltype) then
		!
		! Teste si le fichier est bien lfa.
		!
		call lfatest(iulent,clnfe,lllfa)
		if(lllfa) then
			write(*,fmt='(a)') 'lfa'
		else
			write(*,fmt='(a)') 'NON_lfa'
		endif
		stop
	endif
	call lfaouv(iulent,clnfe,'R')
	!
	! --------------------------------------------------------------------------
	! **   Lecture des articles de documentation.
	!
	! Lecture du premier article: indice en 4 lettres de l'experience.
	!
	call lfalecc(iulent,'INDICE EXPERIENCE',1,clnamx,ilong,ierr)
	!
	! Lecture du 2eme    article: DATE.
	!
	call lfaleci(iulent,'DATE',11,idatef,ilong,ierr)
	!
	! Lecture du 3eme    article: DOCFICHIER.
	!
	call lfaleci(iulent,'DOCFICHIER',17,idocfi,ilong,ierr)
	idom=idocfi(15) ! nombre de domaines.
	ilev=idocfi(6) ! nombre de niveaux.
	!
	! Lecture du 4eme    article: ECHEANCE.
	!
	call lfalecr(iulent,'ECHEANCE',1,zech,ilong,ierr)
	if(llech2) then
		!
		!-------------------------------------------------
		! L'utilisateur souhaite utiliser comme base
		! la date "moyenne" du run, soit base+ech/2.
		!-------------------------------------------------
		!
		idate_loc=10000*idatef(1)+100*idatef(2)+idatef(3)
		idelta=int(0.5*zech/86400.)
		call daplusj(idate_loc,idelta,idate)
		idatef(3)=mod(idate,100) ; idate=idate/100
		idatef(2)=mod(idate,100) ; idate=idate/100
		idatef(1)=idate
	endif
	if(zech.ge.259200.) then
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
	clech=clze(1:ilze)//clzue
	call lonc(clech,ilech)
	!
	! Lecture de l'ECHEANCEDV.
	!
	call lfacas(iulent,'ECHEANCEDV',cltype,ilong,ierr)
	if(ierr.eq.0) then
		!
		! Cet article existe bien dans le fichier.
		! On le lit.
		!
		call lfalecr(iulent,'ECHEANCEDV',1,zechdv,ilong,ierr)
		if(zechdv.ge.259200.) then
			! Cas de runs de plus de 3 jours >> commentaire en jours
			zechdvo=zechdv/86400.
			clzue=' J'
		else
			! Cas de runs de moins de 3 jours >> commentaire en heures
			zechdvo=zechdv/3600.
			clzue=' H'
		endif
		!
		! Affichage de l'echeance avec deux chiffres apres la virgule.
		! Si l'echeance est voisine d'un entier a mieux que 10**-5 pres,
		! on l'affiche au format entier.
		!
		call reecar(zechdvo,2,2,clze,ilze)
		clechdv=clze(1:ilze)//clzue
		call lonc(clechdv,ilechdv)
	else
		!
		! Cet article n'existe pas dans le fichier.
		! On assimile cette échéance à l'article ECHEANCE.
		!
		zechdv=zech
		clechdv=clech
		ilechdv=ilech
	endif
	!
	! Impression de la valeur de ces articles documentaires.
	!
	if(lli) then
		!
		! Impression de l'indice expérience.
		!
		call lonc(clnamx,ilnamx)
		write(*,'(a)') clnamx(1:ilnamx)
	endif
	if(llb) then
		!
		! Impression de la base.
		!
		write(*,'(i4.4,4(a,i2.2),a,f5.1,a)') idatef(1),'-',idatef(2),'-',idatef(3),'-',idatef(4),':',idatef(5)
	endif
	if(llbs) then
		!
		! Impression de la base.
		!
		write(*,'(i4.4,2(i2.2))') idatef(1),idatef(2),idatef(3)
	endif
	if(llbq) then
		!
		! Impression de la base, donnée par son quantième de l'année.
		!
		idate=10000*idatef(1)+100*idatef(2)+idatef(3)
		call quant(idate,iquant)
		write(*,'(i3.3)') iquant
	endif
	if(llbm) then
		!
		! Impression de la base, donnée par son mois réel: MM+(QQ-1)/31.
		!
		zmoisr=real(idatef(2))+real(idatef(3)-1)/31.
		if(zmoisr.ge.10.) then
			write(*,'(f7.4)') zmoisr
		else
			write(*,'(f6.4)') zmoisr
		endif
	endif
	if(llbj) then
		!
		! Impression de la base en jours depuis une date donnée.
		!
		idatecou=idatef(1)*10000+idatef(2)*100+idatef(3)
		zdatecou=real(idatef(4))/24.+real(idatef(5))/1440.
		call ecartdj(idatebj,idatecou,iecart)
		if(zdatecou.eq.0.) then
			!
			!-------------------------------------------------
			! L'heure est nulle.
			! Ecriture du nombre de jours sous forme d'un entier.
			!-------------------------------------------------
			!
			write(*,'(i5.5)') iecart
		else
			!
			!-------------------------------------------------
			! L'heure est non nulle.
			! Ecriture du nombre de jours sous forme d'un réel.
			!-------------------------------------------------
			!
			zecart=iecart+zdatecou
			if(zecart.ge.0.) then
				write(*,'(es13.7)') zecart
			else
				write(*,'(es14.7)') zecart
			endif
		endif
	endif
	if(llbe) then
		!
		! Impression de la base-échéance.
		!
		write(*,'(a,i4.4,4(a,i2.2),2a)') 'BASE ',idatef(1),'-',idatef(2) &
& 		,'-',idatef(3),' ',idatef(4),':',idatef(5),' ECH ',clech(1:ilech)
	endif
	if(lle) then
		!
		! Impression de l'échéance.
		!
		write(*,'(a)') clech(1:ilech)
	endif
	if(lles) then
		!
		! Impression de l'échéance en secondes.
		!
		write(clech,fmt='(f11.2)') zech
		call fillzero(clech,clprint)
		write(*,'(a)') clprint(1:len_trim(clprint))
	endif
	if(llep) then
		!
		! Impression de l'échéance en pas de temps.
		!
		write(*,fmt='(i4.4)') idocfi(5)
	endif
	if(lleh) then
		!
		! Impression de l'échéance en heures.
		!
		zechheures=zech/3600.
		write(clech,fmt='(f10.4)') zechheures
		call fillzero(clech,clprint)
		write(*,'(a)') clprint(1:len_trim(clprint))
	endif
	if(lld) then
		!
		! Impression du nombre de domaines.
		!
		call intcar(idocfi(15),clpri,ilpri)
		write(*,'(a)') clpri(1:ilpri)
	endif
	if(lldc.or.llddd) then
		!
		! Impression de renseignements sur chacun des domaines.
		!
		zconrd=45./atan(1.)
		if(idocfi(1).eq.1) then
			print*,'DOMAINES LIMITES'
		elseif(idocfi(1).eq.5) then
			print*,'DOMAINE GLOBAL'
			stop
		elseif(idocfi(1).eq.6) then
			print*,'BANDES ZONALES'
		else
			print*,'ddhr ERREUR: type de domaine inconnu!...'
			stop
		endif
		if(llddd) then
			clfdoc=clnfe(1:index(clnfe,' ')-1)//'.tmp.dom.doc'
			clfdta=clnfe(1:index(clnfe,' ')-1)//'.tmp.dom.dta'
			iuldoc=22
			iuldta=23
			open(iuldoc,file=clfdoc,form='formatted')
			open(iuldta,file=clfdta,form='formatted')
			clsaut='999.999 999.999' ! saut de plume.
			call lonc(clsaut,ilsaut)
			write(iuldoc,fmt='(9a)') '#FORMAT=LLT'
			write(iuldoc,'(a,i4.4,4(a,i2.2),3a)') '#DATE=',idatef(1),'-' &
& 			,idatef(2),'-',idatef(3),' ',idatef(4),':',idatef(5) &
& 			,' ECH ',clech(1:ilech),'.'
			write(iuldoc,fmt='(9a)') '#TITRE=Domaines DDH de ',clnfe(1:index(clnfe,' ')-1)
			write(iuldoc,fmt='(9a)') '#ORIGINE=',clnfe(1:index(clnfe,' ')-1)
			write(iuldoc,fmt='(9a)') '#LEGENDE_X=longitude (deg)'
			write(iuldoc,fmt='(9a)') '#LEGENDE_Y=latitude (deg)'
		endif
		do jdom=1,idom
			print*,'Domaine ',jdom,':'
			!
			! On lit la documentation du domaine jdom.
			!
			write(clart,fmt='(a,i3.3)') 'DOCD',jdom
			call lfalecr(iulent,clart(1:7),11,zdocd,ilong,ierr)
			!
			! Pour chaque type de domaine, on affiche
			! ses caractéristiques.
			!
			if(nint(zdocd(11)).eq.1.or.nint(zdocd(11)).eq.4) then
				!
				! Type point.
				!
				zlon=zconrd*zdocd(3)
				zlat=zconrd*asin(zdocd(4))
				zlon=zmodyx(zlon,-180.,180.)
				print*,'	type point, longitude=',zlon,', latitude=',zlat
				if(llddd) then
					write(iuldta,fmt='(a)') clsaut(1:ilsaut)
					write(iuldta,*) zlon,zlat
					write(iuldta,*) zlon,zlat
				endif
			elseif(nint(zdocd(11)).eq.2) then
				!
				! Type quadrilatère.
				!
				zlon1=zconrd*zdocd(3)
				zlon2=zconrd*zdocd(5)
				zlon3=zconrd*zdocd(7)
				zlon4=zconrd*zdocd(9)
				!
				zlat1=zconrd*asin(zdocd(4))
				zlat2=zconrd*asin(zdocd(6))
				zlat3=zconrd*asin(zdocd(8))
				zlat4=zconrd*asin(zdocd(10))
				!
				zlon1=zmodyx(zlon1,-180.,180.)
				zlon2=zmodyx(zlon2,-180.,180.)
				zlon3=zmodyx(zlon3,-180.,180.)
				zlon4=zmodyx(zlon4,-180.,180.)
				!
				print*,'	type quadrilatère'
				print*,'	coin1: longitude=',zlon1,', latitude=',zlat1
				print*,'	coin2: longitude=',zlon2,', latitude=',zlat2
				print*,'	coin3: longitude=',zlon3,', latitude=',zlat3
				print*,'	coin4: longitude=',zlon4,', latitude=',zlat4
				if(llddd) then
					write(iuldta,fmt='(a)') clsaut(1:ilsaut)
					write(iuldta,*) zlon1,zlat1
					write(iuldta,*) zlon2,zlat2
					write(iuldta,*) zlon3,zlat3
					write(iuldta,*) zlon4,zlat4
					write(iuldta,*) zlon1,zlat1
				endif
			elseif(nint(zdocd(11)).eq.3) then
				!
				! Type rectangle.
				!
				zlon1=zconrd*zdocd(3)
				zlat1=zconrd*asin(min(1.,max(-1.,zdocd(4))))
				zlon2=zconrd*zdocd(5)
				zlat2=zconrd*asin(min(1.,max(-1.,zdocd(8))))
				!
				zlon1=zmodyx(zlon1,-180.,180.)
				zlon2=zmodyx(zlon2,-180.,180.)
				if(zlon2.lt.zlon1) zlon2=zlon2+360.
				!
				print*,'	type rectangle'
				print*,'	coin1: longitude=',zlon1,', latitude=',zlat1
				print*,'	coin2: longitude=',zlon2,', latitude=',zlat2
				if(llddd) then
					write(iuldta,fmt='(a)') clsaut(1:ilsaut)
					write(iuldta,*) zlon1,zlat1
					write(iuldta,*) zlon2,zlat1
					write(iuldta,*) zlon2,zlat2
					write(iuldta,*) zlon1,zlat2
					write(iuldta,*) zlon1,zlat1
				endif
			elseif(nint(zdocd(11)).eq.5) then
				!
				! Type globe.
				!
				print*,'	type globe entier'
			elseif(nint(zdocd(11)).eq.6) then
				!
				! Type bande zonale.
				!
				zlat=zconrd*asin(zdocd(4))
				print*,'	type bande zonale, de latitude ',zlat
				if(llddd) then
					zlat1=zconrd*asin(1.-(float(jdom-1))*2./float(idocfi(15)))
					zlat2=zconrd*asin(1.-(float(jdom))*2./float(idocfi(15)))
					write(iuldta,fmt='(a)') clsaut(1:ilsaut)
					write(iuldta,*) -180.,zlat1
					write(iuldta,*)  180.,zlat1
					write(iuldta,*)  180.,zlat2
					write(iuldta,*) -180.,zlat2
					write(iuldta,*) -180.,zlat1
				endif
			else
				print*,'ddhr ERREUR: le type de domaine ',nint(zdocd(11)),' n''est pas traité actuellement!...'
				stop
			endif
		enddo
		if(llddd) then
			close(iuldoc)
			close(iuldta)
			print*,'Tracé des domaines porté sur les fichiers'
			print*,clfdoc(1:index(clfdoc,' ')-1)
			print*,clfdta(1:index(clfdta,' ')-1)
		endif
	endif
	if(lln) then
		!
		! Impression du nombre de niveaux.
		!
		call intcar(ilev,clpri,ilpri)
		write(*,'(a)') clpri(1:ilpri)
	endif
	if(llnnn) then
		!
		! Sortie de la courbe p=f(niveaux).
		!
		call lfalecr(iulent,'VPP0',jpprod,zvpp0,ilong,ierr)
		clfdoc=clnfe(1:index(clnfe,' ')-1)//'.tmp.niv.doc'
		clfdta=clnfe(1:index(clnfe,' ')-1)//'.tmp.niv.dta'
		iuldoc=22
		iuldta=23
		open(iuldoc,file=clfdoc,form='formatted')
		open(iuldta,file=clfdta,form='formatted')
		write(iuldoc,fmt='(9a)') '#FORMAT=XV'
		write(iuldoc,'(a,i4.4,4(a,i2.2),3a)') '#DATE=',idatef(1),'-' &
& 		,idatef(2),'-',idatef(3),' ',idatef(4),':',idatef(5) &
& 		,' ECH ',clech(1:ilech),'.'
		write(iuldoc,fmt='(9a)') '#TITRE=Coordonnée pression de ',clnfe(1:index(clnfe,' ')-1)
		write(iuldoc,fmt='(9a)') '#ORIGINE=',clnfe(1:index(clnfe,' ')-1)
		write(iuldoc,fmt='(9a)') '#UNITE=hPa'
		write(iuldoc,fmt='(9a)') '#LEGENDE_X=niveaux'
		write(iuldoc,fmt='(9a)') '#LEGENDE_Y=pression (hPa)'
		do jlev=1,ilev
			zpres(jlev)=0.
		enddo
		do jdom=1,idom
			zpresl=0.
			do jlev=1,ilev
				!
				! On intègre le champ VPP0
				! moyen sur tous les domaines sur la verticale
				! en le multipliant par g/100 pour avoir
				! des hPa.
				!
				zpresl=zpresl+zvpp0(jlev)*9.80665/100.
				zpres(jlev)=zpres(jlev)+zpresl/idom
			enddo
		enddo
		do jlev=1,ilev
			if(jlev.eq.1) then
				zpression=0.5*zpres(jlev)
			else
				zpression=0.5*(zpres(jlev)+zpres(jlev-1))
			endif
			write(iuldta,fmt='(i3,f8.2)') jlev,zpression
		enddo
		close(iuldoc)
		close(iuldta)
		print*,'Tracé des niveaux moyens porté sur les fichiers'
		print*,clfdoc(1:index(clfdoc,' ')-1)
		print*,clfdta(1:index(clfdta,' ')-1)
	endif
	if(llg) then
		!
		! Impression de la grille.
		!
		write(*,*) idocfi(15),' dom., ',ilev,' niv.'
	endif
	if(lltype) then
		!
		! Teste si le fichier est bien lfa.
		!
		write(*,*) idocfi(15),' dom., ',ilev,' niv.'
	endif
	if(lltout) call pridocf(idocfi,idatef,clnamx,zech,zechdv,6)
	!
	! --------------------------------------------------------------------------
	! **   Fermeture des fichiers d'entree.
	!
	call lfafer(iulent)
enddo
end
