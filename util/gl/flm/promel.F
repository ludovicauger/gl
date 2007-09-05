        SUBROUTINE PROMEL(IUFD,INUMER,INLATI,INXLON,IMAX,JMAX)
!***** SUBROUTINE  LIT UN CERTAIN NOMBRE DE CHAMPS 
!                   
!            DU FICHIER 13 et LES MET SUR 11 
!       BUT.
!      ------
!
! 	CETTE SUBROUTINE LIT UN CERTAIN NOMBRE DE CHAMPS
!       DU FICHIER 13 et LES MET SUR 11 
!                  
!
!       METHODE.
!     ------------

!      REMARQUE.
!    ----------------
!
!        SOUS PROGRAMMES EXTERNES
!     ------------------------------
!       facile,faienc,fanion,fm_read_ll
!  lien necessaire 
!-sl /u/dp/marp/marp001/tampon/lib/xrd/xr29/xr29t2_main.01.L0209.x.a\
!-sl /u/perm/mesonh/binaries/libll_new_perle.a\
!  cette librairie n existant pas je fais crasse !
!        REFERENCE.
!     --------------
!
!
!        AUTEUR.
!        --------
!
!        Jean-Marc AUDOIN  CNRM/GMAP/COOPE  23/02/2006
!
!
!        MODIFICATIONS.
!        --------------
! mod JMA 20/12/2006    pour eviter l'appel a libll appel en dur 
!------------------------------------------------------------------
!
        USE PARKIND1, ONLY : JPRB
        IMPLICIT NONE
        INTEGER  :: IUFD
        INTEGER  :: INUMER
        INTEGER  :: KREP, KNGRIB, KNBITS, KSTRON, KPUILA
        LOGICAL  :: LDEXIS , LDCOSP 

        INTEGER,PARAMETER :: INB=6
        INTEGER,PARAMETER :: INBL=7
!         nombre de champ modifie 

!
      INTEGER,PARAMETER::JPXKRK=100 ! maximum length for the comment string

      TYPE FMHEADER
       INTEGER               :: GRID
       INTEGER               :: COMLEN
       CHARACTER(LEN=JPXKRK) :: COMMENT
      END TYPE FMHEADER

	INTEGER  :: INLATI,INXLON
        INTEGER  :: IMAX,JMAX
	INTEGER  :: JI,JJ,JF,IREP,KLENG,KRESP,ILONG,IPOSEX
        INTEGER  :: KLENCH,KKK,II
!-------------------------------------

       CHARACTER(LEN=JPXKRK)::HRECFM
       CHARACTER(LEN=8),DIMENSION(INBL) :: CRECFM =(/
     &  "T2M   ","HU2M  ",
     &  "ZON10M","MER10M","ACPRR ","ACPRS ","ACPRG "/)
!
        CHARACTER (LEN=4)  :: CDPREF
        CHARACTER (LEN=4),DIMENSION (INB) :: CDPREFM =(/
     &  "CLS ","CLS ","CLS ","CLS ","SURF","SURF"/)

        CHARACTER (LEN=16)  :: CDSUFF
        CHARACTER  (LEN=16),DIMENSION (INB) :: CDSUFM = (/
     & "TEMPERATURE  ","HUMI.RELATIVE",
     & "VENT.ZONAL   ","VENT.MERIDIEN",
     & "PREC.EAU.CON ","PREC.NEI.CON "/)
!     
        TYPE(FMHEADER)  :: TPFMH
        INTEGER :: KULOUT=6

!        champ a lire a modifier a reecrire 

         REAL(KIND=JPRB) :: Z_MOD(:,:)
         ALLOCATABLE :: Z_MOD

         REAL        :: Z_TAMP(:,:)
         ALLOCATABLE :: Z_TAMP

         REAL        :: PFIELD(:,:)
         ALLOCATABLE :: PFIELD
         REAL        :: PFIELD2(:,:)
         ALLOCATABLE :: PFIELD2

         REAL(KIND=JPRB) :: ZWORK (:)
         ALLOCATABLE :: ZWORK
         REAL        :: ZBID (:)
         ALLOCATABLE :: ZBID


         REAL        :: ZMAX,ZMIN

!        INITIALISATION
  
         ALLOCATE(Z_MOD(INXLON,INLATI))
         ALLOCATE(Z_TAMP(IMAX,JMAX))
         ALLOCATE(PFIELD(IMAX+2,JMAX+2))
         ALLOCATE(PFIELD2(IMAX+2,JMAX+2))

         JI=0
         KLENG=(IMAX+2)*(JMAX+2)
         Z_MOD=0.
         Z_TAMP=0.
        
        DO JF=1,INB
         
        CDPREF=CDPREFM(JF)
        CDSUFF=CDSUFM(JF)
!
!         test de presence 
!
        CALL FANION ( KREP, IUFD, CDPREF, JI, CDSUFF, LDEXIS,
     &              LDCOSP, KNGRIB, KNBITS, KSTRON, KPUILA )

!      lecture unite 11

         CALL FACILE(IREP,IUFD,CDPREF,JI,CDSUFF,Z_MOD,.FALSE.)
!       test 
          IF(IREP.EQ.0) THEN
          ZMAX=MAXVAL(Z_MOD)
          ZMIN=MINVAL(Z_MOD)
      WRITE(KULOUT,*)"en ",CDPREF,CDSUFF," MAX MIN ",ZMAX," ",ZMIN

          IF(CDSUFF.EQ."PREC.EAU.CON".OR.
     &       CDSUFF.EQ."PREC.NEI.CON") RETURN

!           on s'en va on a tout ce qui nous faut 
          ELSE 
      WRITE(KULOUT,*) 'Absent LECTURE ',IUFD," -> ",CDPREF,CDSUFF
          ENDIF
!       lecture unite 13 
          HRECFM=CRECFM(JF) 

!      CALL  FM_READ_ll(INUMER,HRECFM,.TRUE.,KLENG,PFIELD,
!     &                           TPFMH,KRESP)

       CALL LFINFO (KRESP,INUMER,HRECFM,ILONG,IPOSEX)
       ALLOCATE  (ZWORK(ILONG))
       ALLOCATE  (ZBID(KLENG))
       ZWORK=0.0
       ZBID=0.0
       WRITE(6,*)'READING',TRIM(HRECFM),ILONG
       CALL LFILEC (KRESP,INUMER,HRECFM,ZWORK,ILONG)

!
!        WRITE(*,*) " lfilec ILONG : ",ILONG ," KLENG : ",KLENG
        KLENCH=4

!         test 
          IF (KRESP.NE.0) THEN
!       en cas d'erreur on met a zero et on previent 
       WRITE(KULOUT,*) ' CAUTION CAUTION CAUTION '
       WRITE(KULOUT,*) 'Absent LECTURE ',INUMER," -> ",HRECFM
       WRITE(KULOUT,*) ' FIELD ',CDPREF,CDSUFF,' PUT TO ZERO !'
          PFIELD=0.0
          ELSE
! -------------------

         WRITE(6,*)KLENG,KLENCH,ILONG
         ZBID(1:KLENG)=ZWORK(KLENCH+3+96 : ILONG)
! ca est fait a la louche !!!!!!!!!!!
!          WRITE(*,*) "ZBID"
!           WRITE(*,*) (ZBID(JJ),JJ=1,100)

!        WRITE(KULOUT,*)"en ",CRECFM(JF)," MAX MIN ",MAXVAL(ZBID),
!     &                    " ",MINVAL(ZBID)
          KKK=1
          DO JJ=1,IMAX+2
           DO II=1,IMAX+2
              PFIELD(II,JJ)=ZBID(KKK)
              KKK=KKK+1
           ENDDO
          ENDDO
          ENDIF
!----
          ZMAX=MAXVAL(PFIELD)
          ZMIN=MINVAL(PFIELD)
       WRITE(KULOUT,*)"en ",CRECFM(JF)," MAX MIN ",ZMAX," ",ZMIN

         IF(HRECFM.eq."ACPRS") THEN
!   TRAITEMENT SPECIAL regroupage NEIGE+ GRAUPEL 
           HRECFM=CRECFM(JF+1)
!           CALL  FM_READ_ll(INUMER,HRECFM,.TRUE.,KLENG,PFIELD2,
!     &                           TPFMH,KRESP)
          CALL LFINFO (KRESP,INUMER,HRECFM,ILONG,IPOSEX)
          CALL LFILEC (KRESP,INUMER,HRECFM,ZWORK,ILONG)
          ZBID(1:KLENG)=ZWORK(KLENCH+3+96 : ILONG)
!           Toujours a la louche
          KKK=1
          DO JJ=1,IMAX+2
           DO II=1,IMAX+2
              PFIELD2(II,JJ)=ZBID(KKK)
              KKK=KKK+1
           ENDDO
          ENDDO
!---------------------------------------------------
          ZMAX=MAXVAL(PFIELD2)
          ZMIN=MINVAL(PFIELD2)
       WRITE(KULOUT,*)"en ",CRECFM(JF+1)," MAX MIN ",ZMAX," ",ZMIN
!         on additionne  NEIGE ET GRAUPEL 
           PFIELD(:,:)=PFIELD(:,:)+PFIELD2(:,:) 
!
          ZMAX=MAXVAL(PFIELD)
          ZMIN=MINVAL(PFIELD)
       WRITE(KULOUT,*)"tot ",CRECFM(JF)," MAX MIN ",ZMAX," ",ZMIN
           ENDIF 
    
!         ET on transforme
          Z_TAMP(:,:)=PFIELD(2:IMAX+1,2:JMAX+1)

         ZMAX=MAXVAL(Z_TAMP)
         ZMIN=MINVAL(Z_TAMP)
       WRITE(KULOUT,*) "sous ",CRECFM(JF)," MAX MIN ",ZMAX," ",ZMIN

!
          WRITE(KULOUT,*)'IMAX,JMAX',IMAX,JMAX
          CALL FLUSH(KULOUT)
          Z_MOD(1:IMAX,1:JMAX)=Z_TAMP(:,:)

          ZMAX=MAXVAL(Z_MOD)
          ZMIN=MINVAL(Z_MOD)
       WRITE(KULOUT,*)"tran ",CDPREF,CDSUFF," MAX MIN ",ZMAX," ",ZMIN
!
       WRITE(KULOUT,*)'CALL FAIENC'
         CALL FAIENC(IREP,IUFD,CDPREF,JI,CDSUFF,Z_MOD,.FALSE.)
       WRITE(KULOUT,*)'CALLED FAIENC'
           IF(IREP.NE.0) THEN
            WRITE(KULOUT,*) 'ERREUR ECRITURE ',IUFD," -> ",CDPREF,CDSUFF
            STOP 11
            ENDIF 
           Z_MOD=0.
!       
       IF(HRECFM.eq."ACPRS".OR.HRECFM.eq."ACPRG")  THEN
! on met a zero le champ de neige grande echelle
        CALL FAIENC(IREP,IUFD,'SURF',0,'PREC.NEI.GEC',Z_MOD,.FALSE.)
         IF(IREP.NE.0) THEN
         WRITE(KULOUT,*) 'ERREUR ECRITURE ',IUFD," -> ",CDPREF,CDSUFF
         STOP 11
         ENDIF
       ELSEIF (HRECFM.eq."ACPRR") THEN
!  on met a zero le champ de pluie grande echelle
        CALL FAIENC(IREP,IUFD,'SURF',0,'PREC.EAU.GEC',Z_MOD,.FALSE.)
        IF(IREP.NE.0) THEN
        WRITE(KULOUT,*) 'ERREUR ECRITURE ',IUFD," -> ",CDPREF,CDSUFF
        STOP 11
        ENDIF
       ENDIF
!----
         DEALLOCATE(ZWORK)
         DEALLOCATE(ZBID)

         ENDDO
! 
         DEALLOCATE(Z_MOD)
         DEALLOCATE(Z_TAMP)
         DEALLOCATE(PFIELD)
         DEALLOCATE(PFIELD2)

         RETURN
         END 
