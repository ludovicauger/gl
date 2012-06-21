subroutine pridocf(kdocfi,kdatef,cdnamx,pech,pechdv,kulsor)
! --------------------------------------------------------------------------
! **** *PRIDOCF* Impression du contenu de l'article de doc. DOCFICHIER.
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
! 92-06-05, J.M. Piriou: echeance en secondes lue sur article 'ECHEANCE
! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
!
! --------------------------------------------------------------------------
character*(*) cdnamx
integer kdocfi(17)
integer kdatef(11)
call lonc(cdnamx,ilnamx)
write(kulsor,'(3a,i4.4,4(a,i2.2),a,$)') &
& ' Run ',cdnamx(1:ilnamx),', base ',kdatef(1) &
& ,'-',kdatef(2),'-',kdatef(3),' ',kdatef(4),':',kdatef(5),','
!
!-------------------------------------------------
! Echéance totale.
!-------------------------------------------------
!
if(pech.lt.3600.) then
	!
	! On fournit l'échéance en minutes jusqu'à une heure.
	!
	zech=pech/60.
	write(kulsor,'(a,f5.2,a,$)')' ech tot ',zech,' mn'
elseif(pech.lt.259200.) then
	!
	! On fournit l'échéance en heures jusqu'à 3 jours.
	!
	zech=pech/3600.
	write(kulsor,'(a,f5.2,a,$)')' ech tot ',zech,' h'
else
	!
	! On fournit l'échéance en jours au-delà.
	!
	zech=pech/86400.
	write(kulsor,'(a,f6.2,a,$)')' ech tot ',zech,' j'
endif
!
!-------------------------------------------------
! Echéance variables.
!-------------------------------------------------
!
if(pechdv.ne.pech) then
	if(pechdv.lt.3600.) then
		!
		! On fournit l'échéance en minutes jusqu'à une heure.
		!
		zechdv=pechdv/60.
		write(kulsor,'(a,f5.2,a)')', ech var ',zechdv,' mn.'
	elseif(pechdv.lt.259200.) then
		!
		! On fournit l'échéance en heures jusqu'à 3 jours.
		!
		zechdv=pechdv/3600.
		write(kulsor,'(a,f5.2,a)')', ech var ',zechdv,' h.'
	else
		!
		! On fournit l'échéance en jours au-delà.
		!
		zechdv=pechdv/86400.
		write(kulsor,'(a,f6.2,a)')', ech var ',zechdv,' j.'
	endif
else
	write(kulsor,'(a)') '.'
endif
!
!-------------------------------------------------
! Type de domaines.
!-------------------------------------------------
!
if(kdocfi(1).eq.1) then
	write(kulsor,'(a,$)')' DOMAINES LIMITES'
elseif(kdocfi(1).eq.5) then
	write(kulsor,'(a,$)')' DOMAINE GLOBAL'
elseif(kdocfi(1).eq.6) then
	write(kulsor,'(a,$)')' DOMAINES ZONAUX'
else
	write(kulsor,'(a,$)')' PRIDOCF/ERREUR: type de domaine inconnu!...'
endif
write(kulsor,'(i6,a,$)')kdocfi(5),' pas de temps,'
write(kulsor,'(2(i3,a))') kdocfi(6),' niveaux, ',kdocfi(15),' domaines.'
end
