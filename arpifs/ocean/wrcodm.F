      SUBROUTINE WRCODM

!**** * WRCODM  * - ROUTINE TO WRITE THE COUPLED FIELDS

!     PURPOSE.
!     --------
!        WRITES YOMGCO ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRCODM*

!     EXPLICIT ARGUMENTS :  NONE
!     --------------------


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMGCO

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAITOU
!         FANDAR    (SEE MANIPULATION DE FICHIER ARPEGE)
!         FAIENC
!         FAIRME
!         ETC.

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CHRISTINE DREVETON

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-05-25 (D'APRES WRFU)
!        MODIFIED : 92-06-15 (reset to zero)
!                   92-10-12 by M. Deque (signal for coupling)
!                   93-12-01 modified by L. Terray (compatibility with C90)
!        Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!        Modified 95-04-20 by M. Deque (additional diagnostics)
!        Modified 95-10-11 by T. Stockdale (proper unit numbers for pipes)
!        Modified 96-09-18 by P. Marquet : Unsigned modifs (15R2) of G.
!                                Mosdzynski : 2D arrays -> 1D arrays
!        Modified 97-05-05 by JPh. Piedelievre (Distributed Memory)
!        Modified 98-03-15 by M. Deque : correction of suffixes    
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!-----------------------------------------------------------------------

      USE YOMDPHY  , ONLY : NTSSG
      USE YOMLUN   , ONLY : NULCO
      USE YOMDIM   , ONLY : NDGLG    ,NDLON
      USE YOMGCO   , ONLY : STRSU    ,STRSV    ,FCHAS    ,FRSOS    ,
     &            FHUMS    ,RUIST    ,FCHLL    ,FCHLN    ,FCHSS    ,
     &            FHUML    ,FHUMN    ,FRLDS    ,QWPRO    ,TMAX2    ,
     &            TMIN2    ,HSNOW    ,TSUR2    ,TSTS     ,TSFL
      USE YOMDYN   , ONLY : TSTEP
      USE YOMOP    , ONLY : CFNSH    ,CNMCA    ,MAXFIELD ,NAGDIO
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : NCONF
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMMP    , ONLY : MYPROC   ,NSTROUT

      IMPLICIT LOGICAL (L)

      CHARACTER CLFNSH*16,CLAR1*5,CLAR2*4
      CHARACTER CLFCFIC*16,CLPROC*3
      PARAMETER(JPNCHP=99)
      CHARACTER*13 CLNCHP(JPNCHP)
      CHARACTER*4  CLPREF
!     * Remark: the actual useful dimension for ZREALG is NGPTOTG.
!       Dimension NDLON*(NDGLG+2) is kept for consistency with DIWRGRID.
      REAL ZREALG(NDLON*(NDGLG+2),MAXFIELD)
      CHARACTER*16 CLPARA(MAXFIELD)
      CHARACTER*8  CLTYP(MAXFIELD)
      INTEGER      ILEV(MAXFIELD)
      REAL ZVALCO(2+NDLON*(NDGLG+2),MAXFIELD)
      REAL ZZVALCO(2+NDLON*(NDGLG+2))
      CHARACTER CLNOMA(MAXFIELD)*16
      CHARACTER CLLNOM*(16)
      INTEGER ILNOMA (MAXFIELD)
      INTEGER ILONGD (MAXFIELD)

      INTEGER IDATEF(11)
!          SORRY DOCTOR : THE NEXT LINE INVOLVES A CRAY FUNCTION
      INTEGER IFLAG,GETPID

!     -------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      CLNOMA=""

      ISTEP=MAX(0,NSTEP+1)

!*       1.1   LISTE DES CHAMPS
      CLNCHP( 1)='STRESS U'
      CLNCHP( 2)='STRESS V'
      CLNCHP( 3)='FLUX CHALEUR'
      CLNCHP( 4)='RAYT.SOLAIRE'
      CLNCHP( 5)='FLUX HUMI'
      CLNCHP( 6)='RUISSEL.'
      CLNCHP( 7)='FLU.CHA.LATL'
      CLNCHP( 8)='FLU.CHA.LATN'
      CLNCHP( 9)='FLU.CHA.SENS'
      CLNCHP(10)='PLUIE TOTALE'
      CLNCHP(11)='NEIGE TOTALE'
      CLNCHP(12)='RAYT THER DE'
      CLNCHP(13)='RESERVOIR'
      CLNCHP(14)='TEMP.MAXI'
      CLNCHP(15)='TEMP.MINI'
      CLNCHP(16)='HAUTEUR NEIGE'
      CLNCHP(17)='TEMPERATURE'
      CLNCHP(18)='TSTS'
      CLNCHP(19)='TSFL'

!*       1.2   PROCESSEUR D'IO
      IF ( MYPROC.LE.NSTROUT ) THEN
!*       1.3   OPEN FILES
!   PAR EXEMPLE 'ICMCOAAAA' AU LIEU DE 'ICMSHAAAA'
        CLAR1=CFNSH(1:3)//'CO'
        CLAR2=CFNSH(6:9)
        IF(ISTEP.LT.0) THEN
          WRITE(CLFNSH,'(A5,A4,I5.4)') CLAR1,CLAR2,ISTEP
        ELSE
          WRITE(CLFNSH,'(A5,A4,''+'',I4.4)') CLAR1,CLAR2,ISTEP
        ENDIF

        CLFCFIC=CLFNSH
        WRITE(CLPROC,'(I3.3)') MYPROC
        IF (MYPROC.NE.1) THEN
          CLFNSH=CLPROC//'_'//CLFCFIC
        ELSE
          CLFNSH=CLFCFIC
        ENDIF

!   VALEUR MIN DE INBARP COMME DANS CPREP2
        INBARP=1
        INIMES=1
        INBARI=0
        DO JNULCL=1,99
          INQUIRE(UNIT=JNULCL,OPENED=LLOP)
          IF(.NOT.LLOP) EXIT
        ENDDO
        NULCO=JNULCL
        CALL FAITOU(IREP,NULCO,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,.TRUE.,
     &   INIMES,INBARP,INBARI,CNMCA)
        CALL LFIMST(IREP,NULCO,.FALSE.)

!*       1.4   DECIDE ON SUITABLE TIME UNIT.  130  CONTINUE
        ISEC=NINT(REAL(ISTEP)*TSTEP)

!    YEAR
        IDATEF(1)=NINDAT/10000
!    MONTH
        IDATEF(2)=(NINDAT-10000*IDATEF(1) )/100
!    DAY IN THE MONTH
        IDATEF(3)=NINDAT-10000*IDATEF(1)-100*IDATEF(2)
!    HOUR IN THE DAY   (0 OR 12)
        IDATEF(4)=NSSSSS/3600
!    MINUTE IN THE HOUR  (0)
        IDATEF(5)=0

        ISEC=ISEC/3600
        IF(ISEC.LE.0) THEN
!  ANALYSE INITIALISEE
          IDATEF(6)=1
          IDATEF(7)=0
          IDATEF(8)=0
          IDATEF(9)=1
        ELSE
!  PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
          IF(ISEC.LT.65000) THEN
            IDATEF(6)=1
            IDATEF(7)=ISEC
          ELSE
            IDATEF(6)=2
            IDATEF(7)=ISEC/24
          ENDIF
          IDATEF(8)=0
          IDATEF(9)=10
        ENDIF
        IF(NCONF.EQ.701) THEN
!  ANALYSE NON INITIALISEE
          IDATEF(7)=0
          IDATEF(8)=0
          IDATEF(9)=0
        ENDIF

!   D'APRES DOC GRIB, TABLE 5 (ECMWF), IDATEF(10)=N POUR FICHIER DE
!    MOYENNE OU CUMUL DE N PREVISIONS OU ANALYSES (AVEC IDATEF(9)=113 OU 114)
!   CE QUI EST ICI ADAPTE POUR FLUX PHYSIQUES CUMULES TOUS LES PAS DE TEMPS:
!    N EST LE NOMBRE DE PAS DE TEMPS DU CUMUL

        IDATEF(10)=ISTEP
        IDATEF(11)=0
        CALL FANDAR(IREP,NULCO,IDATEF)

!  IDENTIFICATEUR DES FICHIERS D EBAUCHES
        CALL FAUTIF(IREP,NULCO,'ARP')
      ENDIF

!     ---------------------------------------------------------------

!*    2.0   WRITE GRID POINT FIELDS ON *FA* FILE
!     -------------------------------------


      IDIMG=NDLON*(NDGLG+2)
      IFLD=0

!*       2.1   WRITE 2 D FIELDS

      IFLW=1
! STRSU
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,STRSU)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=STRSU(J)
        ENDDO
      ENDIF

      IFLW=2
! STRSV
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,STRSV)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=STRSV(J)
        ENDDO
      ENDIF

      IFLW=3
! FCHAS
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHAS(1,1))
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FCHAS(J,1)
        ENDDO
      ENDIF
      DO JSG=1,NTSSG
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CLTYP(IFLD)=CLPREF
        ILEV(IFLD)=0
        CLPARA(IFLD)=CLNCHP(IFLW)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHAS(1,JSG+1))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=FCHAS(J,JSG+1)
          ENDDO
        ENDIF
      ENDDO

      IFLW=4
! FRSOS
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FRSOS(1,1))
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FRSOS(J,1)
        ENDDO
      ENDIF
      DO JSG=1,NTSSG
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CLTYP(IFLD)=CLPREF
        ILEV(IFLD)=0
        CLPARA(IFLD)=CLNCHP(IFLW)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FRSOS(1,JSG+1))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=FRSOS(J,JSG+1)
          ENDDO
        ENDIF
      ENDDO

      IFLW=5
! FHUMS
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FHUMS(1,1))
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FHUMS(J,1)
        ENDDO
      ENDIF
      DO JSG=1,NTSSG
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CLTYP(IFLD)=CLPREF
        ILEV(IFLD)=0
        CLPARA(IFLD)=CLNCHP(IFLW)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FHUMS(1,JSG+1))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=FHUMS(J,JSG+1)
          ENDDO
        ENDIF
      ENDDO

      IFLW=6
! RUIST
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,RUIST)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=RUIST(J)
        ENDDO
      ENDIF

      IFLW=7
! FCHLL
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHLL(1,1))
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FCHLL(J,1)
        ENDDO
      ENDIF
      DO JSG=1,NTSSG
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CLTYP(IFLD)=CLPREF
        ILEV(IFLD)=0
        CLPARA(IFLD)=CLNCHP(IFLW)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHLL(1,JSG+1))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=FCHLL(J,JSG+1)
          ENDDO
        ENDIF
      ENDDO

      IFLW=8
! FCHLN
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHLN(1,1))
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FCHLN(J,1)
        ENDDO
      ENDIF
      DO JSG=1,NTSSG
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CLTYP(IFLD)=CLPREF
        ILEV(IFLD)=0
        CLPARA(IFLD)=CLNCHP(IFLW)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHLN(1,JSG+1))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=FCHLN(J,JSG+1)
          ENDDO
        ENDIF
      ENDDO

      IFLW=9
! FCHSS
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHSS(1,1))
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FCHSS(J,1)
        ENDDO
      ENDIF
      DO JSG=1,NTSSG
        IFLD=IFLD+1
        IOPROC=NAGDIO(1,IFLD)
        WRITE(CLPREF,'(''SU'',I2.2)')JSG
        CLTYP(IFLD)=CLPREF
        ILEV(IFLD)=0
        CLPARA(IFLD)=CLNCHP(IFLW)
        IF(MYPROC.NE.IOPROC) THEN
          CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FCHSS(1,JSG+1))
        ELSE
          DO J=1,NGPTOT
            ZREALG(J,IFLD)=FCHSS(J,JSG+1)
          ENDDO
        ENDIF
      ENDDO

      IFLW=10
! FHUML
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FHUML)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FHUML(J)
        ENDDO
      ENDIF

      IFLW=11
! FHUMN
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FHUMN)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FHUMN(J)
        ENDDO
      ENDIF

      IFLW=12
! FRLDS
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,FRLDS)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=FRLDS(J)
        ENDDO
      ENDIF

      IFLW=13
! QWPRO
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,QWPRO)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=QWPRO(J)
        ENDDO
        CALL FAIENC(IREP,NULCO,'PROF',0,CLNCHP(IFLW),ZREALG,.FALSE.)
      ENDIF

      IFLW=14
! TMAX2
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,TMAX2)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=TMAX2(J)
        ENDDO
        CALL FAIENC(IREP,NULCO,'CLS',0,CLNCHP(IFLW),ZREALG,.FALSE.)
      ENDIF

      IFLW=15
! TMIN2
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,TMIN2)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=TMIN2(J)
        ENDDO
        CALL FAIENC(IREP,NULCO,'CLS',0,CLNCHP(IFLW),ZREALG,.FALSE.)
      ENDIF

      IFLW=16
! HSNOW
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,HSNOW)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=HSNOW(J)
        ENDDO
      ENDIF

      IFLW=17
! TSUR2
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,TSUR2)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=TSUR2(J)
        ENDDO
      ENDIF

      IFLW=18
! TSTS 
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,TSTS)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=TSTS(J)
        ENDDO
      ENDIF

      IFLW=19
! TSFL 
      IFLD=IFLD+1
      IOPROC=NAGDIO(1,IFLD)
      CLTYP(IFLD)='SURF'
      ILEV(IFLD)=0
      CLPARA(IFLD)=CLNCHP(IFLW)
      IF(MYPROC.NE.IOPROC) THEN
        CALL DIWRGRID(IOPROC,IFLD,0,NGPTOT,TSFL)
      ELSE
        DO J=1,NGPTOT
          ZREALG(J,IFLD)=TSFL(J)
        ENDDO
      ENDIF

      NBCO=IFLD
!     ----------------------------------------------------------------

!     ------------------------------------------------------------------

      DO IFLD=1,NBCO
        IF (NAGDIO(1,IFLD).EQ.MYPROC) THEN
           IOPROC=NAGDIO(1,IFLD)
           CALL DIWRGRID(IOPROC,IFLD,1,IDIMG,ZREALG(1,IFLD))
           CALL FACOND (IREP,KNUMER,CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &                 ZREALG(1,IFLD),.FALSE.,CLNOMA(IFLD),ILNOMA(IFLD),
     &                 ZVALCO(1,IFLD),ILONGD(IFLD))
           IF (MYPROC.NE.1)
     &     CALL DICOMOUT(CLNOMA(IFLD),ILNOMA(IFLD),ZVALCO(1,IFLD),
     &                  ILONGD(IFLD),ILONGD(IFLD),IFLD)
            CALL GRNORMA(CLTYP(IFLD),ILEV(IFLD),CLPARA(IFLD),
     &       ZREALG(1,IFLD),NGPTOTG,NULOUT)
        ENDIF
      ENDDO

      JDIM=2+NDLON*(NDGLG+2)
      IF (MYPROC.EQ.1) THEN
        DO IFL=1,NBCO
          IF (NAGDIO(1,IFL).NE.1)
     &    CALL DICOMOUT(CLNOMA(IFL),ILNOMA(IFL),ZVALCO(1,IFL),
     &                  ILONGD(IFL),JDIM,IFL)
          CLLNOM=CLNOMA(IFL)
          ZZVALCO=0.
          ZZVALCO(1:ILONGD(IFL))=ZVALCO(1:ILONGD(IFL),IFL)
          CALL FAISAN (IREP,KNUMER,CLLNOM(1:ILNOMA(IFL)),
     &                 ZZVALCO,ILONGD(IFL))
        ENDDO
      ENDIF

!*       4.    CLOSE FDB, SAVE FILES ETC.
!              --------------------------

      IF (MYPROC.LE.NSTROUT) THEN
        IF(LRFILAF.AND.MYPROC.EQ.1) THEN
          CALL LFILAF(IREP,NULCO,.FALSE.)
        ENDIF
        IF (MYPROC.EQ.1) THEN
           CALL FAIRME(IREP,NULCO,'KEEP')
        ELSE
           CALL FAIRME(IREP,NULCO,'DELETE')
        ENDIF
!JPH    NOT IMPLEMENTED AT THIS STAGE 
!JPH    IF(LMCC03.AND.ISTEP.GT.0)THEN
!JPH      NPIAT=GETPID()
!JPH      WRITE(NCMAFL(1))NPIAT
!JPH      READ(NCMAFL(2))IFLAG
!JPH      WRITE(0,*) 'Signal received from coupler pid=',IFLAG
!JPH      WRITE(0,*) ' If pid not equal to ',NPICP,' PROBLEM!!!'
!JPH    ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       5.    RESET TO ZERO
!              -------------

      CALL SUGCO0DM

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRCODM
