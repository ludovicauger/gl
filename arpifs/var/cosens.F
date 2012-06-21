      SUBROUTINE COSENS

!**** *COSENS*  - ENSTROPHY COST FUNCTION 

!     Purpose.
!     --------
!     EVALUATE THE GRADIENT OF THE ENSTROPHY COST-FUNCTION
!     IN SPECTRAL SPACE. 

!**   Interface.
!     ----------
!        *CALL* *COSENS

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation !!!

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!       T. Bergot  *Meteo France - CNRM/GMME* 

!     Modifications.
!     --------------
!       ORIGINAL : 97-07



!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NF3D     ,NSMAX    ,NUMP
      USE YOMDYN   , ONLY : SIDELP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCOSJR , ONLY : FSPALT
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SPT      ,SPQ      ,SP5T     ,SP5Q     ,SPSP     ,
     &            SP5SP
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMLEG   , ONLY : RW
      USE YOMLCZ   , ONLY : ALAT1    ,ALON1    ,ALAT3    ,ALON3    ,
     &            LOCNORM
      USE YOMMP    , ONLY : MYLEVS   ,NPSP

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
! -------------------------------------------------------------------

      REAL ZSDOM,ZSGLOB,ZVERT
      REAL ZFSPALT(NFLEVL,NF3D)

! -------------------------------------------------------------------

      WRITE(NULOUT,*) 'COSENS : ENTREE DANS COSENS'

!*       1. PRELIMINAIRES
!           --------------   

!         1.1 Mise a zero des tableaux


      ZFSPALT(:,:)=0.
      ZSDOM=0.
      ZSGLOB=0.
      ZVERT=0.


!         1.3 Calcul de la surface du domaine et de la surface globale


      if (LOCNORM) THEN

        CALL COSSMQ(ZSGLOB,ZSDOM,ZVERT)
        WRITE(NULOUT,*)'COSENS : SURFACE GLOBALE SGLOB= ', ZSGLOB
        WRITE(NULOUT,*)'COSENS : SURFACE DOMAINE SDOM= ', ZSDOM
      ELSE
        ZSGLOB=1.
        ZSDOM=1.
      ENDIF


!      --------------------------------------------------------------

!*       2. CALCUL DU GRADIENT ET DE LA FONCTION COUT
!           -----------------------------------------

!         2.1 Initialisation des tableaux spectraux par le resultat de  
!             l'integration directe (trajectoire)    



      SPVOR(:,:)=SP5VOR(:,:)
      SPDIV(:,:)=SP5DIV(:,:)
      SPT(:,:)=SP5T(:,:)
      SPQ(:,:)=SP5Q(:,:)
      IF (NPSP.EQ.1) THEN
        SPSP(:)=SP5SP(:)
      ENDIF


!              2.2 Mask        


      IF(LOCNORM) THEN
        CALL   STEPO('0K0000000')
        CALL STEPOTL('0GB0L0AA0')
      ENDIF


!      2.3 calcul de la fonction cout par niveau 
!       et calcul du gradient de la fonction cout / tourbillon

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMET=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(IM,1)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR

            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV) 
                   

! traitement VOR

              ZVOR=0.5*(ZSGLOB/ZSDOM)*(SIDELP(ILEV)/RG)
              Z=ZMET*ZVOR*(SPVOR(JLEV,INM))**2
              ZFSPALT(JLEV,1)=ZFSPALT(JLEV,1)+Z
! dJ/dVor       
              SPVOR(JLEV,INM)=ZVOR*SPVOR(JLEV,INM)*2.
! J(Vor)
              IWAVE0=1
              FSPALT(JLEV,1,IWAVE0)=ZFSPALT(JLEV,1)

! mise a zero des autres variables 3D (dJ/dX=0)

              SPDIV(JLEV,INM)=0.
              SPT(JLEV,INM)=0.
              SPQ(JLEV,INM)=0
            ENDDO

! mise a zero des autres variables 2D (dJ/dX=0)

            IF (NPSP.EQ.1) THEN
              SPSP(INM)=0.
            ENDIF

          ENDDO
        ENDDO
      ENDDO

!           2.5 Adjoint Mask 

      IF(LOCNORM) THEN
        CALL STEPOAD('0GB0L0AA0')
      ENDIF



!      --------------------------------------------------------------

!*       3. DIAGNOSTIQUES
!           -------------

      WRITE(NULOUT,*)'COSENS : DIAGNOSTIQUES FCT COUT ENSTROPHY' 
      WRITE(NULOUT,*)'COSENS : contribution par niveaux'
      ZZJ=0.
      DO JLEV=1,NFLEVL
        ZZTOT=0.
        CALL GATHERSUM(ZFSPALT(JLEV,1),ZZTOT,1)
        WRITE(NULOUT,301) 'COSENS : ',JLEV,ZZTOT
301     FORMAT(A9,'LEV',I3,' J=',G13.3)
        ZZJ=ZZJ+ZFSPALT(JLEV,1)
      ENDDO
      ZZTOT=0.
      CALL GATHERSUM(ZZJ,ZZTOT,1)
      WRITE(NULOUT,*) 'COSENS : fonction cout = ',ZZTOT
      WRITE(NULOUT,*)'COSENS : SORTIE DE COSENS'
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE COSENS
