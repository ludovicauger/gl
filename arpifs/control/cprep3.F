      SUBROUTINE CPREP3

!**** *CPREP3*  - extract some fields

!     Purpose.
!     --------
!     extract fields and compute wind

!**   Interface.
!     ----------
!        *CALL* *CPREP3

!        Explicit arguments :     NONE
!        --------------------


!        Implicit arguments :      One name of field
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!          FAITOU
!          FADIES
!          FACILE
!          FAIRME


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        Yves Bouteloup  *DMN*

!     Modifications.
!     --------------
!        Original : 91-04-13
!        (Y.Bouteloup 92-04-15) : Vertical compatibility for input file
!             (Poles or not in input file use of reduce grid)
!        12/05/92: K. YESSAD (METEO-FRANCE CNRM/GMAP): cleaning, doctorization.
!        16/11/92: R. EL KHATIB : common yomdif
!        04/03/93: R. EL KHATIB : use of reduced grid.
!        26/07/94: F. BOUTTIER : correct wind business and cleanup.
!        06/06/95: L. ISAKSEN :  reordering of spectral arrays
!        95-12-22: M.Hamrud   : Change of ZREEL layout
!        98-03-17: R. EL KHATIB : SPREORD
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NINIGG
      USE YOMCT0   , ONLY : LRPOLE
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NSEFRE   ,
     &            NSPEC2
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NHTYP    ,NBDYSZ
      USE YOMOP    , ONLY : CFNISH   ,CFNIGG   ,CNMCA
      USE YOMDIF   , ONLY : JPMAXFI  ,CFIELD   ,CXREF    ,NNIVO    ,
     &            LWIND

      IMPLICIT LOGICAL(L)

      REAL ZRREF(NDLON,0:NDGL+1),ZREXP(NDLON,0:NDGL+1)
      REAL ZLEC1(NDLON*(NDGL+2))
      REAL ZRDIF(NDLON,0:NDGL+1)
      REAL ZSINLA(500),ZAHYBR(100),ZBHYBR(100)
      REAL ZSREFI(NSEFRE)
      REAL ZSREF(NSPEC2)
      REAL ZKHI(1,NSPEC2),ZPSI(1,NSPEC2)
      REAL ZREEL(NBDYSZ),ZSPEC(1,NSPEC2)
      REAL ZU(NBDYSZ),ZV(NBDYSZ)
      INTEGER IDATEF(11),IPSI,IKHI
      INTEGER INLOPA(500),INOZPA(500)
      CHARACTER*16 CLREF,CLEXP,CLKHI,CLPSI,CLPKHI,CLPPSI
      CHARACTER*16 CLLEC
      LOGICAL LLVENT,LLKHI,LLPSI,LLPOL

!     ------------------------------------------------------------------

!*       1.    START OF ROUTINE.
!              -----------------
      INBARI=0
      INBARP=0
      IREP=0

!*       1.1   INITIALISATIONS

      WRITE(NULOUT,*) ' ENTRANCE IN CPREP3   !!!!!!! '
      IPSI=-1
      IKHI=-1
      CLLEC='CADRE LECTURE'
      CLPSI='FONC.COURANT    '
      CLKHI='POT.VITESSE     '
      CLPPSI='            '
      CLPKHI='            '
      LLKHI=.FALSE.
      LLPSI=.FALSE.
      LLVENT=.FALSE.

!*      1.2   OPEN INPUT FILE.

      INIMES = 1
      CALL FAITOU(IREP,NINISH,.TRUE.,CFNISH,'OLD',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CLLEC)
      CALL LFIMST(IREP,NINISH,.FALSE.)
      CALL LFILAF(IREP,NINISH,.FALSE.)
      CALL FADIES(IREP,NINISH,IDATEF)
      CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     & INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREFER,ZAHYBR,
     & ZBHYBR,.FALSE.)
      ZEPS2=1.E-10
      IF (INLOPA(1).NE.INXLON) THEN
        IF(INLOPA(1).EQ.16) THEN
          IHTYP = 1
          WRITE(NULOUT,*) 'FILE HAS REDUCED GRID '
        ELSE
          IHTYP = 2
          WRITE(NULOUT,*) 'FILE HAS REDUCED GRID - ECMWF'
        ENDIF
      ELSE
        WRITE(NULOUT,FMT='(A)') ' FILE HAS COMPLETE GRID '
        IHTYP = 0
      ENDIF
      IF (ZSINLA(1).GT.1.-ZEPS2) THEN
        LLFICP=.TRUE.
        WRITE(NULOUT,FMT='(A)') ' FILE CONTAINS POLES '
        IPLUS=1
        IST=INLOPA(1)+1
      ELSE
        LLFICP=.FALSE.
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        IPLUS=0
        IST=1
      ENDIF
      IF (LLFICP.AND.INLATI.NE.NDGL+2) THEN
        WRITE(NULOUT,FMT='(A)') ' INTERNAL FILE INCONSISTENCY '
        CALL ABOR1('CPREP3: ABOR1 CALLED')
      ELSEIF (.NOT.LLFICP.AND.INLATI.NE.NDGL) THEN
        WRITE(NULOUT,FMT='(A)') ' INTERNAL FILE INCONSISTENCY '
        CALL ABOR1('CPREP3: ABOR1 CALLED')
      ENDIF

!*      1.3   OPEN RETURN FILE.

      INBARP=3
      CALL FAITOU(IREP,NINIGG,.TRUE.,CFNIGG,'UNKNOWN',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,NINIGG,.FALSE.)
      CALL FANDAR(IREP,NINIGG,IDATEF)

!     ------------------------------------------------------------------

!*       2.    MAIN LOOP OF ROUTINE.
!              ---------------------

      DO JM=1,JPMAXFI
        IF (NNIVO(JM).NE.-1) THEN
          IF (NNIVO(JM).NE.0) THEN

!*          2.1   READ SPECTRAL FIELDS.

            CALL FACILE(IREP,NINISH,CXREF(JM)
     &           ,NNIVO(JM),CFIELD(JM),ZSREFI,.TRUE.)
            CALL SPREORD(1,ZSREFI,ZSREF,.TRUE.)

!                MAIN WIND TESTING

            WRITE(NULOUT,*) 'JM=',JM,' CFIELD=',CFIELD(JM)
            IF (LWIND.AND.(CFIELD(JM)(1:10).EQ.CLKHI(1:10))) THEN
              WRITE(NULOUT,*) ' LLKHI IS SET'
              LLKHI=.TRUE.
              DO JSE=1,NSPEC2
                ZKHI(1,JSE)=ZSREF(JSE)
              ENDDO
              IKHI=NNIVO(JM)
              CLPKHI=CXREF(JM)
            ELSEIF (LWIND.AND.(CFIELD(JM)(1:10).EQ.CLPSI(1:10))) THEN
              WRITE(NULOUT,*) ' LLPSI IS SET'
              LLPSI=.TRUE.
              DO JSE=1,NSPEC2
                ZPSI(1,JSE)=ZSREF(JSE)
              ENDDO
              IPSI=NNIVO(JM)
              CLPPSI=CXREF(JM)
            ENDIF

!*          2.2   RETURN IN GRID POINT SPACE OR COMPUTE WIND.

            LLVENT
     &       =LLKHI.AND.LLPSI.AND.(IPSI.EQ.IKHI).AND.(CLPPSI.EQ.CLPKHI)

            IF (.NOT.(LLKHI.OR.LLPSI)) THEN
              WRITE(NULOUT,*) 'WRITING A NON-WIND FIELD:',CFIELD(JM)
              CLREF=CFIELD(JM)
              DO JSE=1,NSPEC2
                ZSPEC(1,JSE)=ZSREF(JSE)
              ENDDO
              CALL SPEREESM(1,1,ZSPEC,ZREEL,.FALSE.)
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  ZLEC1(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL))
                ENDDO
                INDEX=INDEX+NLOEN(JGL)
              ENDDO
              CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLREF
     &         ,ZLEC1,.FALSE.)
            ELSEIF (LLVENT) THEN
              WRITE(NULOUT,*) 'COMPUTING AND WRITING WIND COMPONENTS'
              LLPOL=LRPOLE.AND.(NDGSA.LE.0)
              CALL SPEUVSM(ZPSI,ZKHI,ZU,ZV,1,1,2,LLPOL)
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  ZLEC1(INDEX+JLON)=ZU(JLON+NSTAGP(JGL))
                ENDDO
                INDEX=INDEX+NLOEN(JGL)
              ENDDO
              CLREF='U_COMPONENT'
              CALL FAIENC(IREP,NINIGG,CLPKHI,IKHI,CLREF,ZLEC1
     &         ,.FALSE.)
              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  ZLEC1(INDEX+JLON)=ZV(JLON+NSTAGP(JGL))
                ENDDO
                INDEX=INDEX+NLOEN(JGL)
              ENDDO
              CLEXP='V_COMPONENT'
              CALL FAIENC(IREP,NINIGG,CLPPSI,IPSI,CLEXP,ZLEC1
     &         ,.FALSE.)
              LLKHI=.FALSE.
              LLPSI=.FALSE.
              LLVENT=.FALSE.
              IPSI=-1
              IKHI=-1
              CLPPSI='            '
              CLPKHI='            '
            ENDIF
          ELSE

!*          2.3  READ GRID POINT FIELDS.

            WRITE(NULOUT,*) 'WRITING A GRID-POINT FIELD:',CFIELD(JM)
            CALL FACILE(IREP,NINISH,CXREF(JM),1,CFIELD(JM),ZLEC1
     &                 ,.FALSE.)
            IF (LLFICP) THEN
              ILEN=INLOPA(1)
            ELSE
              ILEN=0
            ENDIF
            CLREF=CFIELD(JM)
            IF (NHTYP.EQ.IHTYP) THEN
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLREF,ZLEC1(IST)
     &         ,.FALSE.)
            ELSEIF (NHTYP.EQ.0) THEN
              DO JGL=1,NDGL
                IGL=JGL+IPLUS
                IF (JGL.GT.NDGL/2) IGL=NDGL-JGL+1+IPLUS
                DO JLON=1,NDLON
                  ILON=NINT( 1.+REAL(JLON-1)*REAL(INLOPA(IGL))/
     &             REAL(NDLON))
                  ILON=1+MOD(ILON-1,INLOPA(IGL))
                  ZRREF(JLON,JGL)=ZLEC1(ILON+ILEN)
                ENDDO
                ILEN=ILEN+INLOPA(IGL)
              ENDDO
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLREF,ZRREF(1,1)
     &         ,.FALSE.)
            ELSEIF (IHTYP.EQ.0) THEN
              WRITE (NULOUT,*) ' GRID CANNOT BE REDUCED !!!'
              CALL ABOR1('CPREP3: ABOR1 CALLED')
            ELSE
              WRITE (NULOUT,*) ' REDUCED GRID CANNOT BE MODIFIED !!!'
              CALL ABOR1('CPREP3: ABOR1 CALLED')
            ENDIF
          ENDIF
        ELSE
          GOTO 300
        ENDIF
!                END OF MAIN LOOP
      ENDDO

!     ------------------------------------------------------------------

!*       3.    CLOSE FILES.
!              ------------
 300  CONTINUE
      CALL LFILAF(IREP,NINIGG,.FALSE.)
      CALL FAIRME(IREP,NINISH,'UNKNOWN')
      CALL FAIRME(IREP,NINIGG,'UNKNOWN')

      RETURN
      END SUBROUTINE CPREP3
