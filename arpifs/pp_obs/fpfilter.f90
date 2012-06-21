      SUBROUTINE FPFILTER


      USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT
      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NSMAX    ,NCMAX    ,NTMAX,   NUMP
      USE YOMFPC   , ONLY : NFPDOM
      USE YOMFPF   , ONLY : NFMAX    ,RFPFIL   ,RFPMAT
      USE YOMLFI   , ONLY : NIMES    ,NFACTD
      USE YOMLAP   , ONLY : MYMS

#ifdef DOC

!**** *FPFILTER*  - COMPUTE MATRIXES FOR POST-PROCESSING SPECTRAL FILTER

!     PURPOSE.
!     --------
!        To initialize the filtering matrixes for the post-processing of
!        derivatives

!**   INTERFACE.
!     ----------
!       *CALL* *FPFILTER*

!        EXPLICIT ARGUMENTS
!        --------------------
!           None.

!       IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        D. Giard : 94-12-22  gestion des fichiers de matrices
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     CLDICO  : name of a record on matrix LFI file
!     ZDICOLU : dilat./contract. matrix elements related to a zonal wave number
!     ZDICO   : same as ZDICOLU, overdimensioned up to the nearest odd number
!     ZSPECT  : vector in the spectral work sphere
!     ZSPECC  : vector in the spectral geographical sphere
!     ZFILTC  : filtered vector in the spectral geographical sphere

      CHARACTER*16 CLDICO
      REAL ZSPECT(2*((NTMAX+1)/2)+1,NSMAX+1)
      REAL ZSPECC(2*((NCMAX+1)/2)+1,NSMAX+1)
      REAL ZFILTC(2*((NCMAX+1)/2)+1,NSMAX+1)
      REAL ZDICO(2*((NCMAX+1)/2)+1,2*((NTMAX+1)/2)+1)
      REAL ZDICOLU((NTMAX+1)*(NCMAX+1))

!     ------------------------------------------------------------------

!*       1.    COMPUTE FILTERING MATRIXES
!              --------------------------


!*    1.1   Allocate matrixes arrays

      ALLOCATE(RFPMAT((NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6,NFPDOM))
      WRITE(NULOUT,9990) 'RFPMAT   ',SIZE(RFPMAT),SHAPE(RFPMAT)
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!*    1.2   Open matrixes LFI files and compute dimensions


      IREP=0
      INARI=0
      INAR=NTMAX+1
      INQUIRE(FILE='MATDILA',IOSTAT=IOS,EXIST=LLEX,OPENED=LLOP)
      LLOPEN= IOS.EQ.0 .AND. LLEX .AND. LLOP
      IF (.NOT.LLOPEN) THEN
        CALL LFIAFM(IREP,NULDILA,NFACTD)
        CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','OLD',.TRUE.,
     &              .FALSE.,NIMES,INAR,INARI)
        CALL LFIAFM(IREP,NULCONT,NFACTD)
        CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','OLD',.TRUE.,
     &              .FALSE.,NIMES,INAR,INARI)
      ELSE
        CALL LFIPOS(IREP,NULDILA)
        CALL LFIPOS(IREP,NULCONT)
      ENDIF

      ICMXSUR=2*((NCMAX+1)/2)+1
      ITMXSUR=2*((NTMAX+1)/2)+1

!*    1.3   Compute filtering matrixes for each zonal wavenumber


!     DO JM=0,NSMAX
!
! Distinguish : cases Serial or Distributed Memory
!
      IF (LMESSP) THEN
        JMIN=1
        JMAX=NUMP
      ELSE
        JMIN=0
        JMAX=NSMAX
      ENDIF

      DO JMLOC=JMIN,JMAX

        IF(LMESSP) THEN
          JM=MYMS(JMLOC)
        ELSE
          JM=JMLOC
        ENDIF

        ISRANGE=NSMAX+1-JM
        ITRANGE=NTMAX+1-JM
        ICRANGE=NCMAX+1-JM
        IF (JM.EQ.0) WRITE (CLDICO,'(A,I5.4)') 'WNUM 0000'
        IF (JM.GT.0) WRITE (CLDICO,'(A,I5.4)') 'WNUM',JM

!*    1.3.1   Canonical injection into the geographical sphere


        DO JF=1,ISRANGE
          DO JN=JM,NTMAX
            ZSPECT(JN+1-JM,JF)=0.
          ENDDO
          ZSPECT(JF,JF)=1.
        ENDDO

        CALL LFILEC(IREP,NULDILA,CLDICO,ZDICOLU,ITRANGE*ICRANGE)

        IND=-ICRANGE
        DO JT=1,ITRANGE
          IND=IND+ICRANGE
          DO JC=1,ICRANGE
            ZDICO(JC,JT)=ZDICOLU(IND+JC)
          ENDDO
        ENDDO

        CALL MXMAOP(ZDICO,1,ICMXSUR,ZSPECT,1,ITMXSUR,ZSPECC,1,ICMXSUR,
     &   ICRANGE,ITRANGE,ISRANGE)


!*    1.3.2   Computation of filtering matrix for each subdomain


        CALL LFILEC(IREP,NULCONT,CLDICO,ZDICOLU,ITRANGE*ICRANGE)

        IND=-ICRANGE
        DO JT=1,ITRANGE
          IND=IND+ICRANGE
          DO JC=1,ICRANGE
            ZDICO(JC,JT)=ZDICOLU(IND+JC)
          ENDDO
        ENDDO

        DO JDOM=1,NFPDOM
          IF (NFMAX(JDOM).LT.NCMAX) THEN
            DO JF=1,ISRANGE
              DO JN=JM,NCMAX
                ZFILTC(JN+1-JM,JF)=ZSPECC(JN+1-JM,JF)*RFPFIL(JN,JDOM)
              ENDDO
            ENDDO

            CALL MXMAOP(ZDICO,ICMXSUR,1,ZFILTC,1,ICMXSUR,ZSPECT,1,
     &       ITMXSUR,ITRANGE,ICRANGE,ISRANGE)

            ISM=(NSMAX+1)*(NSMAX+2)*(2*NSMAX+3)/6
     &       -(NSMAX+1-JM)*(NSMAX+2-JM)*(2*NSMAX+3-2*JM)/6
            DO JF=1,ISRANGE
              ISF=ISM+(ISRANGE)*(JF-1)
              DO JN=JM,NSMAX
                RFPMAT(ISF+JN+1-JM,JDOM)=MIN(1.,MAX(-1.,ZSPECT(JN+1-JM,
     &           JF)))
              ENDDO
            ENDDO

          ENDIF
        ENDDO

      ENDDO

      IF (.NOT.LLOPEN) THEN
        CALL LFIFER(IREP,NULDILA,'UNKNOWN')
        CALL LFIFER(IREP,NULCONT,'UNKNOWN')
      ENDIF

      RETURN
      END SUBROUTINE FPFILTER
