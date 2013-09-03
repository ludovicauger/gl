      program decod_bufrWWW
c
c**************************************************************
c     Lecture de messages BUFR sur fichier et decodage
c     Adapter les parameter en fonction des decodages.
c**************************************************************
c
#     include "parameter.F"
c
c     PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
c    1          JSEC4=   2,JELEM=80000,JSUBS=400,JCVAL=150 ,JBUFL=64000,
c    2          JBPW =  32,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
c    3          JWORK=360000,JKEY=46)
C
c     parameter (kelem=450,kvals=360000)
c     parameter (kelem=9000,kvals=360000)
c     parameter (kelem=20000,kvals=360000)
      parameter (kelem=18000,kvals=4096000)
c 
      parameter (kdlen=4)
c
c declaration
c
      dimension kbuff(jbufl)
c
      dimension ksup(jsup)  ,ksec0(jsec0),ksec1(jsec1)
      dimension ksec2(jsec2),ksec3(jsec3),ksec4(jsec4)
      dimension key  (jkey)
c
      dimension values(kvals)
      dimension ktdlst(kelem),ktdexp(kelem)
      dimension kdata(kdlen)
c                                                                       
      character*64 cnames(kelem)
      character*24 cunits(kelem)
      character*80 cvals(kvals)

      character filename*128, mode*1
c
      logical odecod
      CHARACTER*1 CSEC1(JSEC1*4)
      EQUIVALENCE(KSEC1(1),CSEC1(1))
c
c initialisation
c
      data cnames/kelem*' '/,cunits/kelem*' '/
C
C Fichier a lire par defaut
C
      filename='/tmp/fic_bufr'
C
      odecod=.TRUE.
      mode='r'
c     kinlen=jbufl*5
      kinlen=jbufl
      kret=0
      nb_lu=0
      ierr=0
      RVIND=1.69E+38
      iprint=1

      KERR= 0

      DO 101 I=1,JSEC0
      	KSEC0(I)=0
 101  CONTINUE

      DO 102 I=1,JSEC1
      	KSEC1(I)=0
 102  CONTINUE
 
      DO 103 I=1,JSEC3
      	KSEC3(I)=0
 103  CONTINUE
   
      DO 104 I=1,JSUP
      	KSUP(I)=0
 104  CONTINUE

      DO 105 I=1,JSEC4
      	KSEC4(I)=0
 105  CONTINUE

      DO 106 I=1,JSEC2
      	KSEC2(I)=0
 106  CONTINUE
c
c Ouverture du fichier contenant le BUFR
c
	call pbopen (kunit,filename,mode,kret)
	if ( kret.eq.-1) then
	     print*, 'ERREUR: fichier par defaut pour VISU_BDM: /tmp/fic_bufr'
	     STOP
	end if
	if ( kret.eq.-2) STOP 'ERREUR: nom de fichier invalide'
	if ( kret.eq.-3) STOP 'ERREUR: mode d ouverture specifie non valide'
c
c Boucle de lecture d'un BUFR dans le fichier
c
10      continue
C
        kret=0
	kbufl=0
	call pbbufr (kunit,kbuff,kinlen,koutlen,kret)
	if ( kret.eq.-1 ) then
ccc	     print*, 'FIN DECODAGE BUFR OK: ',kret
	     go to 20
        end if
	if ( kret.eq.-2 ) STOP 'ERREUR: File handling problem'
	if ( kret.eq.-3 ) STOP 'ERREUR: Array to small for product'

	nb_lu=nb_lu+1
c
c taille du BUFR
c
        kbufl=koutlen/4
        if (mod(koutlen,4).ne.0) kbufl=kbufl+1
C
c decodage
c 
c    section 0 1 et 2
c
        CALL BUS012(KBUFL ,KBUFF ,KSUP  ,KSEC0 ,KSEC1,KSEC2,IERR)
            IF(IERR.NE.0) THEN
               print*,' ERREUR BUS012 ERR: ',IERR
               print*,' MESSAGE BUFR NUMERO', nb_lu ,'ERRONE'
               go to 10 
            END IF
c      
c        call buprs0(ksec0)
        call buprs1(ksec1)
c
C
        KEL=KELEM
        IF(KSUP(6).GT.1) THEN
           KEL=KVALS/KSUP(6)
           IF(KEL.GT.KELEM) KEL=KELEM
        END IF
c
        ioutprint = KSUP(6)
C
c    decodage et impression de la section 3
c
c     CALL BUEXS0( KBUFL,KBUFF,KSUP,KSEC0,KERR )
c     CALL BUPRS0(KSEC0)
c     CALL BUEXS1( KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KERR )
c     CALL BUPRS1(KSEC1)
c     print*,'EUROPROFIL CSEC1= ',(CSEC1(l),l=1,jsec1*4)
c     CALL BUEXS2( KBUFL,KBUFF,KSUP,KSEC1,KSEC2,KERR )
c     CALL BUGBTS(KSEC1,KERR)
c     CALL BUEXS3(KBUFL,KBUFF,KSUP,KSEC3,KELEM,CNAMES,CUNITS,KERR)
c        if (KERR.NE.0) print*,' ERREUR DECODAGE SEC3 BUEXS3 ****'
c     CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
c     CALL BUPRS3(KSEC3,KTDLEN,KTDLST,KTDEXL,KTDEXP,KELEM,CNAMES)
c     CALL BUEXS4(KBUFL ,KBUFF ,KSUP  ,KSEC3,KSEC4,
c    1            KELEM ,CNAMES,CUNITS,KVALS,VALUES,CVALS,KERR)
c     call buprt(0,1,ioutprint,KEL,cnames,cunits,cvals,
c    1           kvals,values,ksup,ksec1,ierr)
c
c     CALL BUEXS5(KBUFL,KBUFF,KERR)
c
c  Decodage de tout le bufr
c
      call bufrex(kbufl,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 ,ksec4,
     &                kel,cnames,cunits,kvals,values,cvals,ierr)

      if ( ierr.ne.0) then
           print*,'/// ERREUR: DECODAGE BUFREX: ierr= ',ierr
           print*,'/// ERREUR: bufrex decodage BUFR suivant du fichier'
           GOTO 10
      endif
c
c
c section 1 des europrofil
c
c     print*,'EUROPROFIL CSEC1= ',CSEC1
c     print*,'EUROPROFIL CSEC1= ',(CSEC1(l),l=36,jsec1*4)
c
c
c impression de values
c
c	  print*,'NOMBRE DE NIVEAU= ', values(24)
c          nb_niv= values(24)
c
c	  do 2 i=25,nb_niv*7,7
c	     print*,values(i),' ',values(i+1),' ',values(i+2)
c	     print*,values(i+3),' ',values(i+4)
c	     print*,values(i+5),' ',values(i+6)
c	     print*
c    2     continue
c
c impression section 2
c
c       call bfkey(ksec1,ksec2,key,ksup,kerr)
c       call bfprs2(ksup ,key)
c
c impression section 3
c
c      if (odecod) then
c           call busel(ktdlen,ktdlst,ktdexl,ktdexp,kerr)
c           call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,KEL,cnames)
c           odecod = .FALSE.
c      end if
c
c Expand structure du BUFR BUXDES()
c
c     call buxdes(iprint,ksec1,ktdlen,ktdlst,kdlen,kdata,kelem,
c    &       ktdexl,ktdexp,cnames,cunits,ierr)
C
C
c impression du bufr complet
c
c      print*,'Taille BUFR: ', ksup(8)
c      print*,'Nombre de subsets: ', ksup(6)
c
c      call buprt(0,1,ioutprint,KEL,cnames,cunits,cvals,

       write (*,'(A)') ' '
       write (*,'(A)') '<<<<<<< Visualisation du premier SUBSET >>>>>>>'
       write (*,'(A)') ' '
       call buprt(0,1,1,KEL,cnames,cunits,cvals,
     &           kvals,values,ksup,ksec1,ierr)
C
      goto 10
C
20    continue ! fin de fichier
C
c      print*,' Nombre de bufr lus :',nb_lu, ' dans ', filename
C
      call pbclose (kunit,kret)
      if ( kret.ne.0) then
           print*,'probleme pbclose : kret= ',kret 
      endif
      stop

100   continue
      print*,'probleme ouverture du fichier bufr pbopen : kret= ',kret
      stop

      end
