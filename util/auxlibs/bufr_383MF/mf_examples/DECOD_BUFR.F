      program DECOD_BUFR
c
c**************************************************************
c     Lecture de messages BUFR sur fichier et decodage
c     Adapter les parameter en fonction des decodages.
c**************************************************************
c
C
c#include <versionPretrPRT.h> 
      CHARACTER*1024 TEXTEVERSION

c     #include  "parbuf.f"
#include  "parameter.F"
    
     
      PARAMETER (KELEM=160000)
      PARAMETER (KVALS=4096000)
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
      integer ktdlst(kelem),ktdexp(kelem)
      integer kdata(kdlen)
c                                                                       
      character*64 cnames(kelem)
      character*24 cunits(kelem)
      character*80 cvals(kvals)

      character mode*1
c
      logical odecod
      CHARACTER*1 CSEC1(JSEC1*4)
      EQUIVALENCE(KSEC1(1),CSEC1(1))
      CHARACTER*256 CF,COUT,CARG(4)

#ifndef R_4
      REAL*8 EPS, RVIND
      REAL*8 values(KVALS)
      REAL*8 RMINLAT, RMINLON, RMAXLAT, RMAXLON
#else
      REAL   EPS, RVIND
      REAL   values(KVALS)
      REAL   RMINLAT, RMINLON, RMAXLAT, RMAXLON
#endif 
c
C     ------------------------------------------------------------------
C*         0.   Version du pretraitement.
C               -------------------------

      
      TEXTEVERSION="@(#) build name     : 
     &@PretrPRT
     &@(#) build version  : 
     &@PRETRPRTVERSION_F
     &@(#) build url      : 
     &@$HeadURL$
     &@(#) build revision : 
     &@$LastChangedRevision$
     &@(#) build date     : 
     &@$LastChangedDate$
     &@(#) build autor    : 
     &@DSI/OP/BDO@"    
     
c      CALL version_info_f (IARGC(), TEXTEVERSION)
C
c initialisation
c
      data cnames/kelem*' '/,cunits/kelem*' '/

      odecod=.TRUE.
      mode='r'
      kinlen=jbufl*5
      kret=0
      nb_lu=0
      ierr=0
      RVIND=1.7E+38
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
C
C     GET INPUT AND OUTPUT FILE NAME.
C
      NARG=IARGC()
C
      DO J=1,NARG
         CALL GETARG(J,CARG(J))
      ENDDO

      II=0
      IO=0
      DO  J=1,NARG
         IF(CARG(J).EQ.'-i') THEN
            IN=J
         END IF
      ENDDO
      IF(IN.EQ.0) THEN
         PRINT*,'USAGE -- DECOD_BUFR -i infile'
         STOP
      END IF
C
C
      CF=CARG(2)
      ILN=INDEX(CF,' ')
      ILN=ILN-1
c      print*, 'CF(1:ILN)***',CF(1:ILN),'****'
C
C
c ouverture du fichier contenant le BUFR
c
      IRET=0 
      CALL PBOPEN(KUNIT,CF(1:ILN),mode,KRET)
      IF(IRET.EQ.-1) STOP 'OPEN FAILED'
      IF(IRET.EQ.-2) STOP 'INVALID FILE NAME'
      IF(IRET.EQ.-3) STOP 'INVALID OPEN MODE SPECIFIED'
      
c
c boucle de lecture d'un BUFR dnas le fichier
c
10    continue
C
	kret=0
	kbufl=0
	call pbbufr (kunit,kbuff,kinlen,koutlen,kret)
	if ( kret.eq.-1 ) then
	     print*, 'FIN DE FICHIER OK: ',kret
	     go to 20
        end if
	if ( kret.eq.-2 ) STOP 'File handling problem'
	if ( kret.eq.-3 ) STOP 'Array to small for product'

	nb_lu=nb_lu+1
c
c taille du BUFR
c
        kbufl=koutlen/4
        if (mod(koutlen,4).ne.0) kbufl=kbufl+1

        print*,' ----------------------------------------------------'
        print*,' message: ',nb_lu,' de longueur= ',koutlen,' octets'
	print*,' ----------------------------------------------------'
c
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
        call buprs0(ksec0)
        call buprs1(ksec1)
c
C
        if (ksup(6).gt.1) then
c             print*, '-----------------------------------------'
c             print*, 'Nombre de subsets= ',ksup(6)
c            if (ksup(6).gt.ioutprint) then
c             print*, 'Visualisation des ',ioutprint,' premiers'
c             print*, '-----------------------------------------'
c            endif
              KEL = KVALS/KSUP(6)
        else
              KEL = KELEM
        end if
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
c
c    decodage de tout le bufr
c


      call bufrex(kbufl,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 ,ksec4,
     &                kel,cnames,cunits,kvals,values,cvals,ierr)

      if ( ierr.ne.0) then
           print*,'/// ERREUR AU DECODAGE BUFREX: ierr= ',ierr
           print*,'/// Erreur bufrex decodage BUFR suivant du fichier'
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
c         print*,(values(i),i=1,23)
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

c	do l=1,kel
c		write (*,'(F12.6)') values(l)
c	enddo
c
C
c impression section 2
c
       call bfkey(ksec1,ksec2,key,ksup,kerr)
       call bfprs2(ksup ,key)
c
c impression section 3
c
      if (odecod) then
           call busel(ktdlen,ktdlst,ktdexl,ktdexp,kerr)
           call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,KEL,cnames)
           odecod = .FALSE.
      end if
c

c      DO j=1,ksup(6)

c       ierr=0
c       CALL BUBOX(j,ksup,kel,ktdexp,cnames,cunits,kvals,values,
c     & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)
c       print*,'bubox error',ierr 
c       IF(ierr /= 0) then
c         STOP 1
c       ENDIF
c
c      ENDDO



c Expand structure du BUFR BUXDES()
c
c     call buxdes(iprint,ksec1,ktdlen,ktdlst,kdlen,kdata,kelem,
c    &       ktdexl,ktdexp,cnames,cunits,ierr)
C
C
c impression du bufr complet
c
      print*,'Taille BUFR: ', ksup(8)
      print*,'Nombre de subsets: ', ksup(6)
c
      call buprt(0,1,ioutprint,KEL,cnames,cunits,cvals,
     &           kvals,values,ksup,ksec1,ierr)
c
C
      goto 10
C
20    continue
C
      print*,' nombre de bufr lus :',nb_lu, ' dans ', CF(1:ILN)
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
