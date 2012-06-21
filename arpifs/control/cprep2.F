      SUBROUTINE CPREP2


      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NINIGG
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NDLON    ,NDLSM    ,
     &            NSEFRE   ,NSPEC2
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NHTYP    ,NBDYSZ
      USE YOMOP    , ONLY : CFNISH   ,CFNIGG   ,CNMCA    ,CFNGSH
      USE YOMDIF   , ONLY : JPMAXFI  ,CFIELD   ,CXREF    ,NNIVO    ,
     &            NRETGP   ,LEQUAL
      USE YOMCST   , ONLY : RPI      ,R
      USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM
      USE YOMLEG   , ONLY : RW       ,RLATIG

#ifdef DOC

!**** *CPREP2*  - extract some fields

!     Purpose.
!     --------
!     extract fields and compute difference

!**   Interface.
!     ----------
!        *CALL* *CPREP2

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
!        Original : 90-11-13
!        DATE DU FICHIER, CHAMP 'D' SEUL PAR NRETGP : O.CLARY (GMAP) 91-10
!        (Y.Bouteloup 92-04-15) : Vertical compatibility for input file
!             (Poles or not in input file use of reduce grid)
!        12/05/92: K. YESSAD (METEO-FRANCE CNRM/GMAP): cleaning, doctorization.
!        16/11/92: R. EL KHATIB : common yomdif
!        04/03/93: R. EL KHATIB : logical LEQUAL to compare 2 fields ;
!                                 use of reduced grid.
!        29/12/93: K. YESSAD. NRETGP=2 idem as NRETGP=1 but extra-print
!                             of diagnostics of averages (call to CPEQMS).
!        Modified 95-03-01 by M.Hamrud (F90 re-write)
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of ZREEL layout
!        Modified : 98-03-17  R. El Khatib    SPREORD
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      REAL ZRREF(NDLON,0:NDGL+1),ZREXP(NDLON,0:NDGL+1)
      REAL ZLEC1(NDLON*(NDGL+2)),ZLEC2(NDLON*(NDGL+2))
      REAL ZLECD(NDLON*(NDGL+2))
      REAL ZRDIF(NDLON,0:NDGL+1)
      REAL ZSINLA(500),ZAHYBR(100),ZBHYBR(100)
      REAL ZSREFI(NSEFRE),ZSEXPI(NSEFRE)
      REAL ZSREF(NSPEC2),ZSEXP(NSPEC2),ZSDIF(NSPEC2)
      REAL ZREEL(NBDYSZ,2),ZSPEC(2,NSPEC2)
      INTEGER IDATEF(11),INLOPA(500),INOZPA(500)
      CHARACTER*17 CLREF,CLEXP,CLDIF
      CHARACTER*16 CLLEC
      CHARACTER*5 CLNIV

!     ------------------------------------------------------------------

!*       1.    START OF ROUTINE.
!              -----------------

!*       1.1   INITIALISISATIONS

      WRITE(NULOUT,*) ' ENTRANCE IN CPREP2   !!!!!!! '
      IREP=0
      CLLEC='CADRE LECTURE'

!*      1.2   OPEN EXPERIENCE FILE.

      INIMES=1
      INBARP=0
      INBARI=0
      CALL FAITOU(IREP,NINISH,.TRUE.,CFNISH,'OLD',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CLLEC)
      CALL LFIMST(IREP,NINISH,.FALSE.)
      CALL LFILAF(IREP,NINISH,.FALSE.)
      CALL FADIES(IREP,NINISH,IDATEF)
      IECHE=IDATEF(7)
      INPDTE=IDATEF(10)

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
        ILONG=NDLON*(NDGL+2)
      ELSE
        LLFICP=.FALSE.
        WRITE(NULOUT,FMT='(A)') ' FILE DOES NOT CONTAIN POLES '
        IPLUS=0
        IST=1
        ILONG=NDLON*NDGL
      ENDIF

      IF (LLFICP.AND.INLATI.NE.NDGL+2) THEN
        WRITE(NULOUT,FMT='(A)') ' INTERNAL FILE INCONSISTENCY '
        CALL ABOR1('CPREP2: ABOR1 CALLED')
      ELSEIF (.NOT.LLFICP.AND.INLATI.NE.NDGL) THEN
        WRITE(NULOUT,FMT='(A)') ' INTERNAL FILE INCONSISTENCY '
        CALL ABOR1('CPREP2: ABOR1 CALLED')
      ENDIF

!*      1.3   OPEN REFERENCE FILE.

      CALL FAITOU(IREP,NINMSH,.TRUE.,CFNGSH,'OLD',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CLLEC)
      CALL LFIMST(IREP,NINMSH,.FALSE.)
      CALL LFILAF(IREP,NINMSH,.FALSE.)
      CALL FADIES(IREP,NINMSH,IDATEF)
      IECHR=IDATEF(7)
      INPDTR=IDATEF(10)

!*      1.4   OPEN RETURN FILE.

      INBARP=3
      CALL FAITOU(IREP,NINIGG,.TRUE.,CFNIGG,'UNKNOWN',.TRUE.,
     &              .TRUE.,INIMES,INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,NINIGG,.FALSE.)

!       After GRIB documentation, table 5 (ECMWF), IDATEF(10)=N for file
!        or average or sum of N forecasts or analyses (with IDATEF(9)=113
!        or 114) and IDATEF(9)=5 means a file of differences
!        " RANGE IDATEF(8) - RANGE IDATEF(7) " (here 'D'='E'-'R')
!        adaptated here: IDATEF(10) is a number of time steps of totals.

      IDATEF(7)=IECHR
      IDATEF(8)=IECHE
      IDATEF(9)=5
      IDATEF(10)=INPDTE-INPDTR
      CALL FANDAR(IREP,NINIGG,IDATEF)

!     ------------------------------------------------------------------

!*       2.    MAIN LOOP OF ROUTINE.
!              ---------------------


      DO JM=1,JPMAXFI

        IF (NNIVO(JM).NE.-1) THEN

          IF (NNIVO(JM).NE.0) THEN

!*          2.1   READ SPECTRAL FIELDS AND TEST THE DIFFERENCE IF REQUIRED

            CALL FACILE(IREP,NINMSH,CXREF(JM)
     &           ,NNIVO(JM),CFIELD(JM),ZSREFI,.TRUE.)
            CALL SPREORD(1,ZSREFI,ZSREF,.TRUE.)
            CALL FACILE(IREP,NINISH,CXREF(JM)
     &           ,NNIVO(JM),CFIELD(JM),ZSEXPI,.TRUE.)
            CALL SPREORD(1,ZSEXPI,ZSEXP,.TRUE.)

            DO JSE=1,NSPEC2
              ZSDIF(JSE)=ZSEXP(JSE)-ZSREF(JSE)
            ENDDO
            IF (LEQUAL) THEN
              IF (NNIVO(JM).NE.1) THEN
                WRITE(UNIT=CXREF(JM)(2:),FMT='(I5)') NNIVO(JM)
              ENDIF
              ZDIF=0.
              DO JSE=1,NSPEC2
                ZDIF=MAX(ZDIF,ABS(ZSDIF(JSE)))
              ENDDO
              IF (ZDIF.EQ.0.) THEN
                WRITE(NULOUT,FMT='(A8,A20,A14)')
     &           ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE IDENTICAL'
              ELSE
                WRITE(NULOUT,FMT='(A8,A20,A14)')
     &           ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE DIFFERENT'
                DO JSE=1,NSPEC2
                  WRITE(NULOUT,FMT='(A7,I5,3(A5,E13.6))')
     &             ' JSE = ',JSE, ' E = ',ZSEXP(JSE),
     &             ' R = ',ZSREF(JSE), ' D = ',ZSDIF(JSE)
                ENDDO
              ENDIF
            ENDIF

            IF (NRETGP.EQ.1.OR.NRETGP.EQ.2) THEN

!*             2.2   RETURN IN GRID POINT SPACE.

              DO JSE=1,NSPEC2
                ZSPEC(1,JSE)=ZSREF(JSE)
                ZSPEC(2,JSE)=ZSEXP(JSE)
              ENDDO

              CALL SPEREESM(2,2,ZSPEC,ZREEL,.FALSE.)

              INDEX=0
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  ZLEC1(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL),1)
                  ZLEC2(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL),2)
                  ZLECD(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL),2)-
     &             ZREEL(JLON+NSTAGP(JGL),1)
                ENDDO
                INDEX=INDEX+NLOEN(JGL)
              ENDDO

              CLREF='R'//CFIELD(JM)
              CLEXP='E'//CFIELD(JM)
              CLDIF='D'//CFIELD(JM)

              IF (NRETGP.EQ.2) THEN

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                IF (CXREF(JM).EQ.'S') THEN
                  WRITE(NULOUT,'(1X,A,A,A,I3,A)')
     &             ' FIELD: ',CFIELD(JM),' AT LEVEL NUMBER ',
     &             NNIVO(JM),'.'
                ELSEIF
     &           (CXREF(JM).EQ.'SURF'.OR.CXREF(JM).EQ.'SPECSURF') THEN
                  WRITE(NULOUT,'(1X,A,A,A)')
     &             ' FIELD: SURFACE ',CFIELD(JM),'.'
                ELSEIF (CXREF(JM).EQ.'P') THEN
                  WRITE(UNIT=CLNIV,FMT='(I5)') NNIVO(JM)/100
                  WRITE(NULOUT,'(1X,A,A,A,A,A)')
     &             ' FIELD: ',CLNIV,' hPa ',CFIELD(JM),'.'
                ELSEIF (CXREF(JM).EQ.'MSL') THEN
                  WRITE(NULOUT,'(1X,A,A,A)')
     &             ' FIELD: MEAN SEA LEVEL ',CFIELD(JM),'.'
                ELSE
                  WRITE(NULOUT,'(1X,A)') ' WRONG CXREF ---> ABORT.'
                  CALL ABOR1('CPREP2: ABOR1 CALLED')
                ENDIF

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' ---------------------- '
                WRITE(NULOUT,*) ' I  REFERENCE FIELDS  I '
                WRITE(NULOUT,*) ' ---------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                ILN=1
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLREF,ZLEC1(ILN))
                IGLN=1
                IGLX=NDGNH/2
                ILN=1
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLREF,ZLEC1(ILN))

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' ----------------------- '
                WRITE(NULOUT,*) ' I  EXPERIENCE FIELDS  I '
                WRITE(NULOUT,*) ' ----------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                ILN=1
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLEXP,ZLEC2(ILN))
                IGLN=1
                IGLX=NDGNH/2
                ILN=1
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLEXP,ZLEC2(ILN))

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' -------------------------------- '
                WRITE(NULOUT,*) ' I  DIFFERENCE FIELDS (EXP-REF) I '
                WRITE(NULOUT,*) ' -------------------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                ILN=1
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLDIF,ZLECD(ILN))
                IGLN=1
                IGLX=NDGNH/2
                ILN=1
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLDIF,ZLECD(ILN))

              ENDIF

              CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLREF
     &         ,ZLEC1,.FALSE.)
              CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLEXP
     &         ,ZLEC2,.FALSE.)
              CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLDIF
     &         ,ZLECD,.FALSE.)

            ELSE

!*             2.3  RETURN IN SPECTRAL SPACE

              CLDIF=CFIELD(JM)

              CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLDIF
     &         ,ZSDIF,.TRUE.)

            ENDIF

          ELSE

!*          2.4  READ GRID POINT FIELDS.

            CALL FACILE(IREP,NINMSH,CXREF(JM),1,CFIELD(JM)
     &                 ,ZLEC2,.FALSE.)
            CALL FACILE(IREP,NINISH,CXREF(JM),1,CFIELD(JM)
     &                 ,ZLEC1,.FALSE.)

!*          2.5   COMPUTE DIFFERENCES AND WRITE OUTPUT FIELDS.

            IF (LLFICP) THEN
              ILEN=INLOPA(1)
            ELSE
              ILEN=0
            ENDIF

            CLREF='R'//CFIELD(JM)
            CLEXP='E'//CFIELD(JM)
            CLDIF='D'//CFIELD(JM)

            IF (NHTYP.EQ.IHTYP) THEN
              DO JI=IST,ILONG
                ZLECD(JI)=ZLEC1(JI)-ZLEC2(JI)
              ENDDO
!              For grid point fields (NNIVO=0): only 'D'
!              if NRETGP different from 1.

              IF(NRETGP.EQ.1.OR.NRETGP.EQ.2) THEN
                CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLREF,
     &           ZLEC2(IST),.FALSE.)
                CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLEXP,
     &           ZLEC1(IST),.FALSE.)
              ENDIF
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLDIF,ZLECD(IST)
     &         ,.FALSE.)

              IF (NRETGP.EQ.2) THEN

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                IF (CXREF(JM).EQ.'SURF') THEN
                  WRITE(NULOUT,'(1X,A,A,A)')
     &             ' FIELD: SURFACE ',CFIELD(JM),'.'
                ELSEIF (CXREF(JM).EQ.'PROF') THEN
                  WRITE(NULOUT,'(1X,A,A,A)')
     &             ' FIELD: DEEP ',CFIELD(JM),'.'
                ELSE
                  WRITE(NULOUT,'(1X,A)') ' WRONG CXREF ---> ABORT.'
                  CALL ABOR1('CPREP2: ABOR1 CALLED')
                ENDIF

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' ---------------------- '
                WRITE(NULOUT,*) ' I  REFERENCE FIELDS  I '
                WRITE(NULOUT,*) ' ---------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                ILN=IST
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLREF,ZLEC2(ILN))
                IGLN=1
                IGLX=NDGNH/2
                ILN=IST
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLREF,ZLEC2(ILN))

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' ----------------------- '
                WRITE(NULOUT,*) ' I  EXPERIENCE FIELDS  I '
                WRITE(NULOUT,*) ' ----------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                ILN=IST
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLEXP,ZLEC1(ILN))
                IGLN=1
                IGLX=NDGNH/2
                ILN=IST
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLEXP,ZLEC1(ILN))

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' -------------------------------- '
                WRITE(NULOUT,*) ' I  DIFFERENCE FIELDS (EXP-REF) I '
                WRITE(NULOUT,*) ' -------------------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                ILN=IST
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLDIF,ZLECD(ILN))
                IGLN=1
                IGLX=NDGNH/2
                ILN=IST
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLDIF,ZLECD(ILN))

              ENDIF

            ELSEIF (NHTYP.EQ.0) THEN
              DO JGL=1,NDGL
                IGL=JGL+IPLUS
                IF (JGL.GT.NDGL/2) IGL=NDGL-JGL+1+IPLUS
                DO JLON=1,NDLON
                  ILON=NINT( 1.+REAL(JLON-1)*REAL(INLOPA(IGL))/
     &             REAL(NDLON))
                  ILON=1+MOD(ILON-1,INLOPA(IGL))
                  ZRDIF(JLON,JGL)=ZLEC1(ILON+ILEN)-ZLEC2(ILON+ILEN)
                  ZREXP(JLON,JGL)=ZLEC1(ILON+ILEN)
                  ZRREF(JLON,JGL)=ZLEC2(ILON+ILEN)
                ENDDO
                ILEN=ILEN+INLOPA(IGL)
              ENDDO
!              For grid point fields (NNIVO=0): only 'D'
!              if NRETGP different from 1.

              IF(NRETGP.EQ.1.OR.NRETGP.EQ.2) THEN
                CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLREF,ZRREF(1,1)
     &           ,.FALSE.)
                CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLEXP,ZREXP(1,1)
     &           ,.FALSE.)
              ENDIF
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLDIF,ZRDIF(1,1)
     &         ,.FALSE.)

              IF (NRETGP.EQ.2) THEN

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                IF (CXREF(JM).EQ.'SURF') THEN
                  WRITE(NULOUT,'(1X,A,A,A)')
     &             ' FIELD: SURFACE ',CFIELD(JM),'.'
                ELSEIF (CXREF(JM).EQ.'PROF') THEN
                  WRITE(NULOUT,'(1X,A,A,A)')
     &             ' FIELD: DEEP ',CFIELD(JM),'.'
                ELSE
                  WRITE(NULOUT,'(1X,A)') ' WRONG CXREF ---> ABORT.'
                  CALL ABOR1('CPREP2: ABOR1 CALLED')
                ENDIF

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' ---------------------- '
                WRITE(NULOUT,*) ' I  REFERENCE FIELDS  I '
                WRITE(NULOUT,*) ' ---------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLREF,ZRREF(1,IGLN))
                IGLN=1
                IGLX=NDGNH/2
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLREF,ZRREF(1,IGLN))

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' ----------------------- '
                WRITE(NULOUT,*) ' I  EXPERIENCE FIELDS  I '
                WRITE(NULOUT,*) ' ----------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLEXP,ZREXP(1,IGLN))
                IGLN=1
                IGLX=NDGNH/2
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLEXP,ZREXP(1,IGLN))

                WRITE(NULOUT,*)
                WRITE(NULOUT,*)
                WRITE(NULOUT,*) ' -------------------------------- '
                WRITE(NULOUT,*) ' I  DIFFERENCE FIELDS (EXP-REF) I '
                WRITE(NULOUT,*) ' -------------------------------- '
                WRITE(NULOUT,*)
                IGLN=1
                IGLX=NDGL
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLDIF,ZRDIF(1,IGLN))
                IGLN=1
                IGLX=NDGNH/2
                CALL CPEQMS(0,NDLSM,NDLON,IGLN,IGLX,1,.FALSE.
     &           ,NULOUT,RPI,NLOEN(IGLN),RLATIG(IGLN)
     &           ,NSTAGP(IGLN),NBDYSZ,GELAM,GELAT
     &           ,GM,RW(IGLN),CLDIF,ZRDIF(1,IGLN))

              ENDIF

            ELSEIF (IHTYP.EQ.0) THEN
              WRITE (NULOUT,*) ' GRID CANNOT BE REDUCED !!!'
              CALL ABOR1('CPREP2: ABOR1 CALLED')
            ELSE
              WRITE (NULOUT,*) ' REDUCED GRID CANNOT BE MODIFIED !!!'
              CALL ABOR1('CPREP2: ABOR1 CALLED')
            ENDIF


!*          2.6   COMPARE GRID-POINT FIELD IF REQUIRED
            IF (LEQUAL) THEN
              ZDIF=0.
              INDEX=0
              IF (LLFICP) THEN
                DO JLON=1,NLOEN(1)
                  ZREXP(JLON,0)=ZLEC1(INDEX+JLON)
                  ZRREF(JLON,0)=ZLEC2(INDEX+JLON)
                  ZRDIF(JLON,0)=ZLEC1(INDEX+JLON)-ZLEC2(INDEX+JLON)
                  ZDIF=MAX(ZDIF,ABS(ZRDIF(JLON,0)))
                ENDDO
                INDEX=INDEX+NLOEN(1)
              ENDIF
              DO JGL=1,NDGL
                DO JLON=1,NLOEN(JGL)
                  ZREXP(JLON,JGL)=ZLEC1(INDEX+JLON)
                  ZRREF(JLON,JGL)=ZLEC2(INDEX+JLON)
                  ZRDIF(JLON,JGL)=ZLEC1(INDEX+JLON)-ZLEC2(INDEX+JLON)
                  ZDIF=MAX(ZDIF,ABS(ZRDIF(JLON,JGL)))
                ENDDO
                INDEX=INDEX+NLOEN(JGL)
              ENDDO
              IF (LLFICP) THEN
                DO JLON=1,NLOEN(NDGL)
                  ZREXP(JLON,NDGL+1)=ZLEC1(INDEX+JLON)
                  ZRREF(JLON,NDGL+1)=ZLEC2(INDEX+JLON)
                  ZRDIF(JLON,NDGL+1)=ZLEC1(INDEX+JLON)-ZLEC2(INDEX+JLON)
                  ZDIF=MAX(ZDIF,ABS(ZRDIF(JLON,NDGL+1)))
                ENDDO
              ENDIF
              IF (ZDIF.EQ.0.) THEN
                WRITE(NULOUT,FMT='(A8,A20,A14)')
     &           ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE IDENTICAL'
              ELSE
                WRITE(NULOUT,FMT='(A8,A20,A14)')
     &           ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE DIFFERENT'
                IF (LLFICP) THEN
                  DO JLON=1,NLOEN(1)
                    WRITE(NULOUT,FMT='(A7,I3,A8,I3,3(A5,E13.6))')
     &               ' JGL = ', 0 , ' JLON = ',JLON,
     &               ' E = ',ZREXP(JLON, 0 ),' R = ',ZRREF(JLON, 0 ),
     &               ' D = ',ZRDIF(JLON, 0 )
                  ENDDO
                ENDIF
                DO JGL=1,NDGL
                  DO JLON=1,NLOEN(JGL)
                    WRITE(NULOUT,FMT='(A7,I3,A8,I3,3(A5,E13.6))')
     &               ' JGL = ',JGL, ' JLON = ',JLON,
     &               ' E = ',ZREXP(JLON,JGL),' R = ',ZRREF(JLON,JGL),
     &               ' D = ',ZRDIF(JLON,JGL)
                  ENDDO
                ENDDO
                IF (LLFICP) THEN
                  DO JLON=1,NLOEN(NDGL)
                    WRITE(NULOUT,FMT='(A7,I3,A8,I3,3(A5,E13.6))')
     &               ' JGL = ',NDGL+1, ' JLON = ',JLON,
     &               ' E = ',ZREXP(JLON,NDGL+1),
     &               ' R = ',ZRREF(JLON,NDGL+1),
     &               ' D = ',ZRDIF(JLON,NDGL+1)
                  ENDDO
                ENDIF
              ENDIF
            ENDIF

          ENDIF

        ELSE
          GOTO 300
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       3.    CLOSE FILES.
!              ------------
 300  CONTINUE

      CALL LFILAF(IREP,NINIGG,.FALSE.)
      CALL FAIRME(IREP,NINMSH,'UNKNOWN')
      CALL FAIRME(IREP,NINISH,'UNKNOWN')
      CALL FAIRME(IREP,NINIGG,'UNKNOWN')

      RETURN
      END SUBROUTINE CPREP2
