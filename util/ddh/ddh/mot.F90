program mot
! --------------------------------------------------------------
! **** *MOT* Fournit le n-ième mot d'une chaîne.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur:   97-01, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
! En sortie:
! --------------------------------------------------------------
implicit none
CHARACTER*200 :: CLC
CHARACTER*200 :: CLCRIM
CHARACTER*200 :: CLNUM
CHARACTER*200 :: CLRES
INTEGER(KIND=4) :: IARG
INTEGER(KIND=4) :: IARGCP
INTEGER(KIND=4) :: ICRIM
INTEGER(KIND=4) :: ILMOT
INTEGER(KIND=4) :: ILRES
INTEGER(KIND=4) :: INUM
LOGICAL :: LLDROITE

character*160 clmot(180)
iarg=iargcp() ! nombre d'arguments.
if(iarg /= 3) then
	print*,' '
	print*,'Fourniture du n-ième mot d''une chaîne de caractères.'
	print*,' '
	print*,'Utilisation: mot crim n chaîne'
	print*,' '
	print*,'	avec crim critère de mot:'
	print*,'		1 si mot=suite continue de [non (blancs ou tabulations)].'
	print*,'		  (NON BLANCS)'
	print*,'		2 si mot=suite continue de [a-z,A-Z,0-9,.,_].'
	print*,'		  (LETTRES OU NOMBRES)'
	print*,'		3 si mot=suite continue de [0-9,E,e,+,-,.].'
	print*,'		  (NOMBRES)'
	print*,'		4 si mot=suite continue de [a-z,A-Z,0-9].'
	print*,'		  (LETTRES OU NOMBRES ENTIERS)'
	print*,'		5 si mot=suite continue de [a-z,A-Z,0-9,_,-].'
	print*,'		  (NOMS AVEC SOULIGNES OU TIRETS)'
	print*,'		6 si mot=suite continue de [non (- ou . ou blancs ou tabulations)].'
	print*,'		7 si mot=suite continue de [non .].'
	print*,'		8 si mot=suite continue de [0-9].'
	print*,'		  (NOMBRES ENTIERS)'
	print*,'		9 si mot=suite continue de [non /].'
	print*,'		  (EX: REPERTOIRES UNIX)'
	print*,'		10 si mot=suite continue de [non ,].'
	print*,'		< 0 si mot=suite continue de [non CHAR(-kcrim)].'
	print*,'	avec n rang du mot dans la chaîne chaîne'
	print*,'		n > 0: comptage à partir de la gauche de la chaîne.'
	print*,'		n < 0: comptage à partir de la droite.'
	print*,'Exemples:'
	print*,'	mot 3 3 ''8_4 5.6 8_7 toto'' retournera ''5.6'' sur output standard.'
	print*,'	mot 5 3 ''8_4 5.6 8_7 toto'' retournera ''6'' sur output standard.'
	print*,'	mot 7 1 ''8_4 5.6 8_7 toto'' retournera ''8_4 5'' sur output standard.'
	print*,'	mot 7 -1 ''8_4 5.6 8_7 toto'' retournera ''6 8_7 toto'' sur output standard.'
	print*,'	mot 9 3 ''/usr/bin/dev/toto'' retournera ''dev'' sur output standard.'
	stop
endif
call getargp(1,clcrim)
call getargp(2,clnum)
call getargp(3,clc)
read(clnum,fmt=*) inum
if(inum < 0) then
	!
	! Comptage à partir de la droite.
	!
	lldroite=.true.
	inum=-inum
else
	!
	! Comptage à partir de la gauche.
	!
	lldroite=.false.
endif
read(clcrim,fmt=*) icrim
call casc(clc,icrim,clmot,ilmot)
if(inum < 1.or.inum > ilmot) then
	!
	! Le rang du mot fourni par l'utilisateur est absurde.
	!
	!print*,'MOT/ERREUR: le rang du mot demandé est inexistant!...'
	!print*,inum,ilmot
	!stop 'call abort'
	clres='ERREUR:rang_inexistant'
else
	!
	! Le rang du mot fourni par l'utilisateur est correct.
	!
	if(lldroite) then
		!
		! Comptage à partir de la droite.
		!
		clres=clmot(ilmot-inum+1)
	else
		!
		! Comptage à partir de la gauche.
		!
		clres=clmot(inum)
	endif
endif
ilres=len_trim(clres)
write(*,fmt='(a)') clres(1:ilres)
end
