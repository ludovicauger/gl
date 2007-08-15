program ddhbg
! --------------------------------------------------------------------------
! **** *ddhbg*  Bilan d'un fichier de DDH global.
! --------------------------------------------------------------------------
! Sujet:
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
! Auteur:           97-02, J.M. Piriou.
! -------
! Modifications:
! --------------------------------------------------------------------------
implicit none
#include"ddhpar.h"
CHARACTER*200 :: CLARG
CHARACTER*200 :: CLNAMX
CHARACTER*200 :: CLTYPE
INTEGER(KIND=4) :: IARG
INTEGER(KIND=4) :: IARGCP
INTEGER(KIND=4) :: IDOM
INTEGER(KIND=4) :: IERR
INTEGER(KIND=4) :: ILEV
INTEGER(KIND=4) :: ILFIC
INTEGER(KIND=4) :: ILNAMX
INTEGER(KIND=4) :: ILONG
INTEGER(KIND=4) :: JARG
REAL(KIND=8) :: ZCLIM
REAL(KIND=8) :: ZCLIMGPCP
REAL(KIND=8) :: ZG
REAL(KIND=8) :: ZKK
REAL(KIND=8) :: ZNT
REAL(KIND=8) :: ZPP
REAL(KIND=8) :: ZRESIDU
REAL(KIND=8) :: ZRR
REAL(KIND=8) :: ZSOR
REAL(KIND=8) :: ZVCT0
REAL(KIND=8) :: ZVCT1

!
character*240 clfic(jparg)
INTEGER(KIND=4) iul(jparg)
!
INTEGER(KIND=4) idocfi(17)
INTEGER(KIND=4) idatef(11)
!
REAL(KIND=8) zval(jpprod)
REAL(KIND=8) zechflux(jparg)
REAL(KIND=8) zechvar(jparg)
!
! pp.
!
REAL(KIND=8) zpp0(jparg),zpp1(jparg),zitm(jparg)
REAL(KIND=8) zbilpptend(jparg),zbilppdynh(jparg),zbilppdynv(jparg)
REAL(KIND=8) zbilppprec(jparg)
!
! qv.
!
REAL(KIND=8) zbilqvtend(jparg),zbilqvprec(jparg),zbilqvevap(jparg)
REAL(KIND=8) zbilqvdynh(jparg),zbilqvdynv(jparg)
!
! ct.
!
REAL(KIND=8) zbilcttend(jparg),zbilctraysol(jparg),zbilctrayther(jparg) &
& ,zbilctlat(jparg),zbilctsens(jparg)
REAL(KIND=8) zbilctdynh(jparg),zbilctdynv(jparg)
!
character clexp(jparg)*30
REAL(KIND=8) zsens(jparg), zlat(jparg)
!
zg=9.80665
iarg=iargcp()
if(iarg == 0) then
	!
	!-------------------------------------------------
	! Pas d'argument sur la ligne de commande.
	!-------------------------------------------------
	!
	print*,' '
	print*,'Bilan d''un fichier de DDH global sur output standard.'
	print*,' '
	print*,'Utilisation: ddhbg fic1 [fic2] ... [ficn]'
	print*,' '
	stop
endif
!
!-------------------------------------------------
! Saisie de la ligne de commande.
!-------------------------------------------------
!
do jarg=1,iarg
	call getargp(jarg,clarg)
	clfic(jarg)=clarg
	iul(jarg)=10+jarg
enddo
do jarg=1,iarg
	!
	!-------------------------------------------------
	! Ouverture du jarg-ième fichier de DDH.
	!-------------------------------------------------
	!
	call lfaouv(iul(jarg),clfic(jarg),'R')
	!
	!-------------------------------------------------
	! Articles de documentation.
	!-------------------------------------------------
	!
	call lfaleci(iul(jarg),'DATE',11,idatef,ilong,ierr)
	call lfaleci(iul(jarg),'DOCFICHIER',17,idocfi,ilong,ierr)
	ilev=idocfi(6)
	idom=idocfi(15)
	!
	!-------------------------------------------------
	! On contrôle si le fichier est bien global.
	!-------------------------------------------------
	!
	if(idom /= 1) then
		print*,'ddhbg/ERREUR: nombre de domaines > 1!...'
		print*,idom
		stop 'call abort'
	endif
	if(ilev /= 1) then
		print*,'ddhbg/ERREUR: nombre de niveaux > 1!...'
		print*,ilev
		stop 'call abort'
	endif
	!
	!-------------------------------------------------
	! Nom des expériences.
	!-------------------------------------------------
	!
	call lfalecc(iul(jarg),'INDICE EXPERIENCE',1,clnamx,ilong,ierr)
	ilnamx=len_trim(clnamx)
	clexp(jarg)=clnamx
	!
	!-------------------------------------------------
	! Echéance.
	!-------------------------------------------------
	!
	call lfacas(iul,'ECHEANCEDV',cltype,ilong,ierr)
	if(ierr == 0) then
		!
		! L'article ECHEANCEDV existe.
		! C'est lui qui est à utiliser pour les tendances
		! de variables.
		!
		call lfalecr(iul(jarg),'ECHEANCEDV',jpprod,zval,ilong,ierr)
		zechvar(jarg)=zval(1)
		call lfalecr(iul(jarg),'ECHEANCE',jpprod,zval,ilong,ierr)
		zechflux(jarg)=zval(1)
	else
		!
		! L'article ECHEANCEDV n'existe pas.
		! On utilise la même durée pour variables et flux.
		!
		call lfalecr(iul(jarg),'ECHEANCE',jpprod,zval,ilong,ierr)
		zechvar(jarg)=zval(1)
		zechflux(jarg)=zval(1)
	endif
	!
	!-------------------------------------------------
	! Impression de l'autodocumentation du fichier DDH.
	!-------------------------------------------------
	!
	write(*,'(2a)') ' '
	ilfic=len_trim(clfic(jarg))
	print*,'Fichier ',clfic(jarg)(1:ilfic)
	call pridocf(idocfi,idatef,clnamx,zechflux(jarg),zechvar(jarg),6)
enddo
!
!-------------------------------------------------
! On crée une ligne renseignant les indices expériences
! des différents fichiers de DDH.
!-------------------------------------------------
!
write(*,'(2a)') ' '
write(*,'(a,$)')  '                                CLIM'
do jarg=1,iarg
	call lfalecc(iul(jarg),'INDICE EXPERIENCE',1,clnamx,ilong,ierr)
	ilnamx=len_trim(clnamx)
	write(*,'(2a,$)') '   ',clnamx(1:ilnamx)
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
call lignesep(iarg)
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Précipitations        mm/jour'
zclimgpcp=2.7
zclim=zclimgpcp ! clim GPCP tirée de l'article du BAMS vol 78, 1997.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FQTPRECICOL',jpprod,zval,ilong,ierr)
	zsor=zval(2)/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'FQTPRECICON',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(2)/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'FQTPRECISTL',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(2)/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'FQTPRECISTN',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(2)/zechflux(jarg)*86400.
	zbilqvprec(jarg)=-zsor
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
do jarg=1,iarg
	call lfalecr(iul(jarg),'TQVDIVFLUHOR',jpprod,zval,ilong,ierr)
	zbilqvdynh(jarg)=zval(1)/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'FQVFLUVERTDYN',jpprod,zval,ilong,ierr)
	zbilqvdynv(jarg)=(zval(2)-zval(1))/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'TCTDIVFLUHOR',jpprod,zval,ilong,ierr)
	zbilctdynh(jarg)=zval(1)/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTFLUVERTDYN',jpprod,zval,ilong,ierr)
	zbilctdynv(jarg)=(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'TPPDIVFLUHOR',jpprod,zval,ilong,ierr)
	zbilppdynh(jarg)=zval(1)/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'FPPFLUVERTDYN',jpprod,zval,ilong,ierr)
	zbilppdynv(jarg)=(zval(2)-zval(1))/zechflux(jarg)*86400.
	call lfalecr(iul(jarg),'FPPSUMFPL    ',jpprod,zval,ilong,ierr)
	zbilppprec(jarg)=(zval(2)-zval(1))/zechflux(jarg)*86400.
enddo
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Evaporation           mm/jour'
zclim=-zclimgpcp ! clim GPCP tirée de l'article du BAMS vol 78, 1997.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FQVTUR     ',jpprod,zval,ilong,ierr)
	zsor=zval(2)/zechflux(jarg)*86400.
	zbilqvevap(jarg)=-zsor
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Sol. net sommet         W*m-2'
zclim=235.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYSOL1',jpprod,zval,ilong,ierr)
	zsor=zval(1)/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'IR.  net sommet         W*m-2'
zclim=-235.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYTER1',jpprod,zval,ilong,ierr)
	zsor=zval(1)/zechflux(jarg)
	zbilctrayther(jarg)=(zval(1)-zval(2))/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Sol. net sol            W*m-2'
zclim=168.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYSOL1',jpprod,zval,ilong,ierr)
	zsor=zval(2)/zechflux(jarg)
	zbilctraysol(jarg)=(zval(1)-zval(2))/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'IR.  net sol            W*m-2'
zclim=-66.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYTER1',jpprod,zval,ilong,ierr)
	zsor=zval(2)/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Bil. rad sommet         W*m-2'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYTER1',jpprod,zval,ilong,ierr)
	zsor=zval(1)/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTRAYSOL1',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(1)/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Bil. rad sol            W*m-2'
zclim=102.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYTER1',jpprod,zval,ilong,ierr)
	zsor=zval(2)/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTRAYSOL1',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(2)/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Bil. rad atm            W*m-2'
zclim=-102.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTRAYTER1',jpprod,zval,ilong,ierr)
	zsor=(zval(1)-zval(2))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTRAYSOL1',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(1)-zval(2))/zechflux(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Sensible                W*m-2'
zclim=-24.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTTUR    ',jpprod,zval,ilong,ierr)
	zsor=(zval(2)-zval(1))/zechflux(jarg)
	zsens(jarg)=zsor
	zbilctsens(jarg)=-zsor
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Latent                  W*m-2'
zclim=-78.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'FCTPRECICOL',jpprod,zval,ilong,ierr)
	zsor=(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECICON',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECISTL',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECISTN',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECCSCOL',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECCSCON',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECCSSTL',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	call lfalecr(iul(jarg),'FCTPRECCSSTN',jpprod,zval,ilong,ierr)
	zsor=zsor+(zval(2)-zval(1))/zechflux(jarg)
	zlat(jarg)=zsor
	zbilctlat(jarg)=-zsor
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Sens + lat              W*m-2'
zclim=-102.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	zsor=zsens(jarg)+zlat(jarg)
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
write(*,'(a,$)')  '------------------------------------'
do jarg=1,iarg
	write(*,'(a,$)') '-------'
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Eau vapeur ini         kg*m-2'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VQV0      ',jpprod,zval,ilong,ierr)
	zsor=zval(1)
	zbilqvtend(jarg)=zsor
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Eau vapeur fin         kg*m-2'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VQV1      ',jpprod,zval,ilong,ierr)
	zsor=zval(1)
	zbilqvtend(jarg)=(zsor-zbilqvtend(jarg))/zechvar(jarg)*86400.
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Eau liq+gl ini kg*m-2 ech 100'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VQL0      ',jpprod,zval,ilong,ierr)
	zsor=zval(1)
	call lfalecr(iul(jarg),'VQN0      ',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(1)
	write(*,'(a,f6.1,$)') ' ',100.*zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Eau liq+gl fin kg*m-2 ech 100'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VQL1      ',jpprod,zval,ilong,ierr)
	zsor=zval(1)
	call lfalecr(iul(jarg),'VQN1      ',jpprod,zval,ilong,ierr)
	zsor=zsor+zval(1)
	write(*,'(a,f6.1,$)') ' ',100.*zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Nebulosite    ini           %'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VNT0      ',jpprod,zval,ilong,ierr)
	znt=zval(1)
	call lfalecr(iul(jarg),'VPP0      ',jpprod,zval,ilong,ierr)
	zpp0(jarg)=zval(1)
	zpp=zval(1)
	zsor=100.*znt/zpp
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Nebulosite    fin           %'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VNT1      ',jpprod,zval,ilong,ierr)
	znt=zval(1)
	call lfalecr(iul(jarg),'VPP1      ',jpprod,zval,ilong,ierr)
	zpp0(jarg)=zval(1)
	zpp=zval(1)
	zsor=100.*znt/zpp
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'En. cinetique ini        J/kg'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VKK0      ',jpprod,zval,ilong,ierr)
	zkk=zval(1)
	call lfalecr(iul(jarg),'VPP0      ',jpprod,zval,ilong,ierr)
	zpp0(jarg)=zval(1)
	zpp=zval(1)
	zsor=zkk/zpp
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'En. cinetique fin        J/kg'
zclim=0.
write(*,'(a,f6.1,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'VKK1      ',jpprod,zval,ilong,ierr)
	zkk=zval(1)
	call lfalecr(iul(jarg),'VPP1      ',jpprod,zval,ilong,ierr)
	zpp1(jarg)=zval(1)
	zpp=zval(1)
	zsor=zkk/zpp
	write(*,'(a,f6.1,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
call lignesep(iarg)
!
!-------------------------------------------------
! Bilan de masse d'air sec.
!-------------------------------------------------
!
! Légendes.
!
write(*,'(9a)') 'Bilan de masse d''air sec (Pa/jour)'
write(*,'(9a)')  '           tend =    dynh  +  dynv  +  prec +  residu'
write(*,fmt=1300) 'CLIM   ',' ',0.,' =',0.,0.,0.,0.
1300	format(2a,f7.2,a,4(f8.2,1x))
do jarg=1,iarg
	!
	! Calcul de la tendance.
	!
	zbilpptend(jarg)=(zpp1(jarg)-zpp0(jarg))/zechvar(jarg)*86400.
	!
	! Estimation du résidu.
	!
	zresidu=zbilpptend(jarg)-zbilppdynh(jarg)-zbilppdynv(jarg)-zbilppprec(jarg)
	!
	! Affichage.
	!
	write(*,fmt=1300) clexp(jarg)(1:7),' ',zbilpptend(jarg)*zg,' =',zbilppdynh(jarg)*zg,zbilppdynv(jarg)*zg,zbilppprec(jarg)*zg,zresidu*zg
enddo
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
call lignesep(iarg)
!
!-------------------------------------------------
! Bilan de vapeur d'eau.
!-------------------------------------------------
!
! Légendes.
!
write(*,'(9a)') 'Bilan de vapeur d''eau (flux de qv en mm/jour)'
write(*,'(9a)')  '          tend = prec + evapo + dynh + dynv + residu'
write(*,fmt=1100) 'CLIM   ',' ',0.,' =',-zclimgpcp,zclimgpcp,0.,0.,0.
1100	format(2a,f6.2,a,5(f6.2,1x))
do jarg=1,iarg
	!
	! Estimation du résidu.
	!
	zresidu=zbilqvtend(jarg)-zbilqvprec(jarg)-zbilqvevap(jarg)-zbilqvdynh(jarg)-zbilqvdynv(jarg)
	!
	! Affichage.
	!
	write(*,fmt=1100) clexp(jarg)(1:7),' ',zbilqvtend(jarg),' =',zbilqvprec(jarg),zbilqvevap(jarg),zbilqvdynh(jarg),zbilqvdynv(jarg),zresidu
enddo
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
call lignesep(iarg)
!
!-------------------------------------------------
! Bilan de chaleur.
!-------------------------------------------------
!
! Légendes.
!
write(*,'(9a)') 'Bilan de température (flux en W/m2)'
write(*,'(9a)')  '          tend =    raysol + rayther + latent + sensible + dynh +  dynv +  residu'
write(*,fmt=1200) 'CLIM   ',' ',0.,' =',67.,-169.,78.,24.,0.,0.,0.
1200	format(2a,f6.0,a,1x,7f9.0)
do jarg=1,iarg
	!
	! Calcul de la tendance en W/m2.
	!
	call lfalecr(iul(jarg),'VCT1',jpprod,zvct1,ilong,ierr)
	call lfalecr(iul(jarg),'VCT0',jpprod,zvct0,ilong,ierr)
	zbilcttend(jarg)=(zvct1-zvct0)/zechvar(jarg)
	!
	! Estimation du résidu.
	!
	zresidu=zbilcttend(jarg)-zbilctraysol(jarg)-zbilctrayther(jarg)-zbilctlat(jarg)-zbilctsens(jarg)-zbilctdynh(jarg)-zbilctdynv(jarg)
	!
	! Affichage.
	!
	write(*,fmt=1200) clexp(jarg)(1:7),' ',zbilcttend(jarg),' =' &
& 	,zbilctraysol(jarg),zbilctrayther(jarg) &
& 	,zbilctlat(jarg),zbilctsens(jarg),zbilctdynh(jarg),zbilctdynv(jarg),zresidu
enddo
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
call lignesep(iarg)
!
!-------------------------------------------------
! Flux sur continent.
!-------------------------------------------------
!
write(*,'(a)')  'Flux sur CONTINENT:'
!
!-------------------------------------------------
! Lecture de la fraction de terre.
!-------------------------------------------------
!
!
!-------------------------------------------------
! On crée une ligne renseignant les indices expériences
! des différents fichiers de DDH.
!-------------------------------------------------
!
write(*,'(2a)') ' '
write(*,'(a,$)')  '                                CLIM'
do jarg=1,iarg
	call lfalecc(iul(jarg),'INDICE EXPERIENCE',1,clnamx,ilong,ierr)
	ilnamx=len_trim(clnamx)
	write(*,'(2a,$)') '    ',clnamx(1:ilnamx)
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Fraction de terre           %'
zclim=29.
write(*,'(a,f7.2,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'S01_0     ',jpprod,zval,ilong,ierr)
	zitm(jarg)=zval(1)
	zsor=100.*zitm(jarg)
	write(*,'(a,f7.2,$)') ' ',zsor
	if(zitm(jarg) == 0.) then
		!
		!-------------------------------------------------
		! En cas de domaine entièrement sur mer,
		! on préfère faire 0/1 que 0/0!...
		!-------------------------------------------------
		!
		zitm(jarg)=1.
	endif
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Precipitations        mm/jour'
zclim=2.02
write(*,'(a,f7.2,$)') ' ',zclim
do jarg=1,iarg
	zrr=0.
	call lfalecr(iul(jarg),'G08       ',jpprod,zval,ilong,ierr)
	zrr=zrr+zval(1)
	call lfalecr(iul(jarg),'G09       ',jpprod,zval,ilong,ierr)
	zrr=zrr+zval(1)
	call lfalecr(iul(jarg),'G10       ',jpprod,zval,ilong,ierr)
	zrr=zrr+zval(1)
	call lfalecr(iul(jarg),'G11       ',jpprod,zval,ilong,ierr)
	zrr=zrr+zval(1)
	zsor=zrr/zechflux(jarg)*86400./zitm(jarg)
	write(*,'(a,f7.2,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Evaporation           mm/jour'
zclim=-1.33
write(*,'(a,f7.2,$)') ' ',zclim
do jarg=1,iarg
	zrr=0.
	call lfalecr(iul(jarg),'G12       ',jpprod,zval,ilong,ierr)
	zrr=zrr+zval(1)
	call lfalecr(iul(jarg),'G13       ',jpprod,zval,ilong,ierr)
	zrr=zrr+zval(1)
	zsor=zrr/zechflux(jarg)*86400./zitm(jarg)
	write(*,'(a,f7.2,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Rayonnement thermique   W*m-2'
zclim=0.
write(*,'(a,f7.2,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'G02       ',jpprod,zval,ilong,ierr)
	zsor=zval(1)/zechflux(jarg)/zitm(jarg)
	write(*,'(a,f7.2,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Nouveau champ.
!-------------------------------------------------
!
write(*,'(a,$)')  'Rayonnement solaire     W*m-2'
zclim=0.
write(*,'(a,f7.2,$)') ' ',zclim
do jarg=1,iarg
	call lfalecr(iul(jarg),'G01       ',jpprod,zval,ilong,ierr)
	zsor=zval(1)/zechflux(jarg)/zitm(jarg)
	write(*,'(a,f7.2,$)') ' ',zsor
enddo
write(*,'(2a)') ' '
!
!-------------------------------------------------
! Fermeture des fichiers.
!-------------------------------------------------
!
do jarg=1,iarg
	call lfafer(iul(jarg))
enddo
!
!-------------------------------------------------
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers
! de DDH.
!-------------------------------------------------
!
call lignesep(iarg)
end
subroutine lignesep(karg)
! --------------------------------------------------------------------------
! **** *lignesep* Affichage d'une ligne de tirets.
! --------------------------------------------------------------------------
! Sujet:
! On crée une ligne de séparation
! dont la longueur est proportionnelle au nombre de fichiers de DDH.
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
! Auteur:           97-09, J.M. Piriou.
! -------
! Modifications:
! --------------------------------------------------------------------------
implicit none
INTEGER(KIND=4) :: JARG
INTEGER(KIND=4) :: KARG

write(*,'(a,$)')  '------------------------------------'
do jarg=1,karg
	write(*,'(a,$)') '-------'
enddo
write(*,'(2a)') ' '
end
