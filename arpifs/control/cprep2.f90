      SUBROUTINE CPREP2

      USE PARDIM   , ONLY : JPMXLE   ,JPMXGL
      USE YOMLUN   , ONLY : NULOUT   ,NINMSH   ,NINISH   ,NINIGG
      USE YOMCT0   , ONLY : NQUAD    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NDLON    ,NDLSM    ,
     &            NSEFRE   ,NSPEC2   ,NSMAX    ,NFLEVG   ,NDGSAG   ,
     &            NDGENG
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NHTYP    ,NBDYSZ   ,
     &            NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,NGPTOTG  ,
     &            VP00     ,VALH     ,VBH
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
!        CHIEN
!        Some FA routines: FAITOU,FADIES,FACIES,FANDAR,FACILE,FAIENC,FAIRME
!        Some LFI routines: LFIMST,LFILAF
!        SPREORD,SPEREESM
!        CPEQMS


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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option + cleanings: 
!         - removal of comparison of polar values in files.
!         - removal of argument .FALSE. in 'CALL SPEREESM'.
!         - use CHIEN to compare the frames to the namelist variables,
!           and the frames each other.
!         - bugs corrections, major cleaning. 
!         - correction of false comments.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     LOCAL CHARACTER:
      CHARACTER*17 CLREF,CLEXP,CLDIF
      CHARACTER*16 CLLEC,CLLECR
      CHARACTER*5 CLNIV

!     LOCAL INTEGER:
      INTEGER IDATEF(11),INLOPA(JPMXGL/2),INOZPA(JPMXGL/2)
      INTEGER IDATEFR(11),INLOPAR(JPMXGL/2),INOZPAR(JPMXGL/2)
      INTEGER ISTAGP0(NDGLG)

!     LOCAL REAL: 
      REAL ZRREF(NDLON,NDGLG),ZREXP(NDLON,NDGLG),ZRDIF(NDLON,NDGLG)
!     * Remark: the actual useful dimension for arrays ZLECR, ZLECE, ZLECD
!       may be lower than NDLON*(NDGLG+2) according to the values of LLFICP,
!       LLFICPR, IHTYP, IHTYPR and NHTYP.
      REAL ZLECR(NDLON*(NDGLG+2)),ZLECE(NDLON*(NDGLG+2))
      REAL ZLECD(NDLON*(NDGLG+2))
      REAL ZSINLA(JPMXGL/2),ZAHYBR(JPMXLE),ZBHYBR(JPMXLE)
      REAL ZSINLAR(JPMXGL/2),ZAHYBRR(JPMXLE),ZBHYBRR(JPMXLE)
      REAL ZSREFI(NSEFRE),ZSEXPI(NSEFRE)
      REAL ZSREF(NSPEC2),ZSEXP(NSPEC2),ZSDIF(NSPEC2)
      REAL ZREEL(NBDYSZ,2),ZSPEC(2,NSPEC2)
      REAL ZGEMU(NDGSAG:NDGENG)

!     ------------------------------------------------------------------

!*       1.    START OF ROUTINE.
!              -----------------

!*       1.1   INITIALISISATIONS

      WRITE(NULOUT,*)
      WRITE(NULOUT,*) ' ENTRANCE IN CPREP2   !!!!!!! '
      WRITE(NULOUT,*)
      IF (LMESSP) THEN
        WRITE(NULOUT,*) ' DM CODE NOT AVAILABLE FOR CPREP2.'
        CALL ABOR1('CPREP2: ABOR1 CALLED')
      ENDIF

      IREP=0
      CLLEC='CADRE LECTURE'
      IREPR=0
      CLLECR='CADRE LECTURR'
      ZEPS2=1.E-10

!     * Index for arrays containing NGPTOTG grid-point values.
!       ISTAGP0(JGL) gives the index of the element (jlon=1,jgl=JGL).
      ISS=1
      DO JGL=1,NDGLG
        ISTAGP0(JGL)=ISS 
        ISS=ISS+NLOENG(JGL)
      ENDDO

!     * Min and Max latitudes for diagnostics done in CPEQMS.
      IGLN1=1
      IGLX1=NDGLG
      IDEB1=ISTAGP0(IGLN1)
      IGLN2=1
      IGLX2=NDGNH/2
      IDEB2=ISTAGP0(IGLN2)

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

!     * First reading of the EXP frame to get IHTYP and ZSINLA. 
      CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     & INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREFER,ZAHYBR,
     & ZBHYBR,.FALSE.)

      IF (INLOPA(1).NE.INXLON) THEN
        IF(INLOPA(1).EQ.16) THEN
          IHTYP = 1
          WRITE(NULOUT,*) 'EXP FILE HAS REDUCED GRID '
        ELSE
          IHTYP = 2
          WRITE(NULOUT,*) 'EXP FILE HAS REDUCED GRID - ECMWF'
        ENDIF
      ELSE
        WRITE(NULOUT,FMT='(A)') ' EXP FILE HAS COMPLETE GRID '
        IHTYP = 0
      ENDIF
      IF (ZSINLA(1).GT.1.-ZEPS2) THEN
        WRITE(NULOUT,FMT='(A)') ' EXP FILE CONTAINS POLES '
        IPLUS=1
        ILENE=INLOPA(1)
      ELSE
        WRITE(NULOUT,FMT='(A)') ' EXP FILE DOES NOT CONTAIN POLES '
        IPLUS=0
        ILENE=0
      ENDIF
      IST=ILENE+1

!     * CHIEN does a second call to FACIES, but we do not want to
!       compare (NHTYP,NLOENG,NMENG) with (IHTYP,INLOPA,INOZPA)
!       in this call to CHIEN.
      CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     & NDGLG,NDLON,INLOPA(1+IPLUS),INOZPA(1+IPLUS),ZGEMU,IHTYP,
     & NFLEVG,VP00,VALH,VBH,
     & NQUAD,0,NDGSAG,NDGENG,ZEPS2,LLFICP,NULOUT)

      WRITE(NULOUT,FMT='(A)')
     & ' NAMELIST DATA ARE CONSISTENT WITH EXP FILE FRAME ONES.'
      WRITE(NULOUT,*)

!*      1.3   OPEN REFERENCE FILE.

      INIMESR=1
      INBARPR=0
      INBARIR=0
      CALL FAITOU(IREPR,NINMSH,.TRUE.,CFNGSH,'OLD',.TRUE.,
     &              .TRUE.,INIMESR,INBARPR,INBARIR,CLLECR)
      CALL LFIMST(IREPR,NINMSH,.FALSE.)
      CALL LFILAF(IREPR,NINMSH,.FALSE.)
      CALL FADIES(IREPR,NINMSH,IDATEFR)
      IECHR=IDATEFR(7)
      INPDTR=IDATEFR(10)

!     * First reading of the REF frame to get IHTYPR and ZSINLAR.
      CALL FACIES(
     & CLLECR,ITYPTRR,ZSLAPOR,ZCLOPOR,ZSLOPOR,ZCODILR,ITRONCR,
     & INLATIR,INXLONR,INLOPAR,INOZPAR,ZSINLAR,INIVERR,ZREFERR,ZAHYBRR,
     & ZBHYBRR,.FALSE.)

      IF (INLOPAR(1).NE.INXLONR) THEN
        IF(INLOPAR(1).EQ.16) THEN
          IHTYPR = 1
          WRITE(NULOUT,*) 'REF FILE HAS REDUCED GRID '
        ELSE
          IHTYPR = 2
          WRITE(NULOUT,*) 'REF FILE HAS REDUCED GRID - ECMWF'
        ENDIF
      ELSE
        WRITE(NULOUT,FMT='(A)') ' REF FILE HAS COMPLETE GRID '
        IHTYPR = 0
      ENDIF
      IF (ZSINLAR(1).GT.1.-ZEPS2) THEN
        WRITE(NULOUT,FMT='(A)') ' REF FILE CONTAINS POLES '
        IPLUSR=1
        ILENR=INLOPAR(1)
      ELSE
        WRITE(NULOUT,FMT='(A)') ' REF FILE DOES NOT CONTAIN POLES '
        IPLUSR=0
        ILENR=0
      ENDIF
      ISTR=ILENR+1

!     * CHIEN does a second call to FACIES, but we do not want to
!       compare (NHTYP,NLOENG,NMENG) with (IHTYPR,INLOPAR,INOZPAR)
!       in this call to CHIEN.
      CALL CHIEN(CLLEC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,
     & NDGLG,NDLON,INLOPAR(1+IPLUSR),INOZPAR(1+IPLUSR),ZGEMU,IHTYPR,
     & NFLEVG,VP00,VALH,VBH,
     & NQUAD,0,NDGSAG,NDGENG,ZEPS2,LLFICPR,NULOUT)

      WRITE(NULOUT,FMT='(A)')
     & ' NAMELIST DATA ARE CONSISTENT WITH REF FILE FRAME ONES.'
      WRITE(NULOUT,*)

!*      1.4   COMPARISON OF IHTYP AND IHTYPR.
!             These variables have not been compared to NHTYP in CHIEN.
!             We want to accept the following constraints.
!             - IHTYP is always equal to IHTYPR.
!             - IHTYP can be equal to NHTYP.
!             - If NHTYP=0, IHTYP can be > 0.

      INOCOH=0
!     * Comparison of IHTYPR and IHTYP.
      IF(IHTYPR.NE.IHTYP) THEN
        INOCOH=INOCOH+1
        WRITE(NULOUT,FMT='(A)')
     &   ' The types of reduced grids are inconsistent.'
        WRITE(NULOUT,FMT='(A,I6)')
     &   ' * Type of reduced grid for EXP:',IHTYP
        WRITE(NULOUT,FMT='(A,I6)')
     &   ' * Type of reduced grid for REF:',IHTYPR
      ENDIF
!     * Are IHTYP and NHTYP consistent?
      LLHTYP=.NOT.((NHTYP.EQ.IHTYP).OR.(NHTYP.EQ.0))
      IF (LLHTYP) THEN
        INOCOH=INOCOH+1
        WRITE(NULOUT,FMT='(A)')
     &   ' - Inconsistent values of IHTYP and NHTYP.'
        WRITE(NULOUT,FMT='(A)')
     &   '   Relaunch with NHTYP=0 or NHTYP=IHTYP.'
      ENDIF

      WRITE(NULOUT,*)
      IF (INOCOH.GT.0) THEN
        CALL ABOR1('CPREP2: ABOR1 CALLED')
      ENDIF

!*      1.5   OPEN RETURN (DIF) FILE.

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

!*      2.1  CASE NNIVO=-1 : EXIT THE LOOP

        IF (NNIVO(JM).EQ.-1) EXIT

!*      2.2  CASE NNIVO > 0 :
!            READ SPECTRAL FIELDS AND TEST THE DIFFERENCE IF REQUIRED

        IF (NNIVO(JM).GT.0) THEN

!*        2.2.1  READ THE SPECTRAL FIELDS.

          CALL FACILE(IREP,NINMSH,CXREF(JM)
     &     ,NNIVO(JM),CFIELD(JM),ZSREFI,.TRUE.)
          CALL SPREORD(1,ZSREFI,ZSREF,.TRUE.)
          CALL FACILE(IREP,NINISH,CXREF(JM)
     &     ,NNIVO(JM),CFIELD(JM),ZSEXPI,.TRUE.)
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
     &         ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE IDENTICAL'
            ELSE
              WRITE(NULOUT,FMT='(A8,A20,A14)')
     &         ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE DIFFERENT'
              DO JSE=1,NSPEC2
                WRITE(NULOUT,FMT='(A7,I5,3(A5,E13.6))')
     &           ' JSE = ',JSE, ' E = ',ZSEXP(JSE),
     &           ' R = ',ZSREF(JSE), ' D = ',ZSDIF(JSE)
              ENDDO
            ENDIF
          ENDIF

!*        2.2.2  COMPUTE DIFFERENCES AND WRITE OUTPUT FIELDS.

          IF (NRETGP.EQ.1.OR.NRETGP.EQ.2) THEN

!*          2.2.2.1  CASE NRETGP > 0: RETURN IN GRID POINT SPACE.

            DO JSE=1,NSPEC2
              ZSPEC(1,JSE)=ZSREF(JSE)
              ZSPEC(2,JSE)=ZSEXP(JSE)
            ENDDO

            CALL SPEREESM(2,2,ZSPEC,ZREEL)

            INDEX=0
            DO JGL=1,NDGLG
              DO JLON=1,NLOENG(JGL)
                ZLECR(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL),1)
                ZLECE(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL),2)
                ZLECD(INDEX+JLON)=ZREEL(JLON+NSTAGP(JGL),2)-
     &           ZREEL(JLON+NSTAGP(JGL),1)
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO

            CLREF='R'//CFIELD(JM)
            CLEXP='E'//CFIELD(JM)
            CLDIF='D'//CFIELD(JM)

            IF (NRETGP.EQ.2) THEN

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              IF (CXREF(JM).EQ.'S') THEN
                WRITE(NULOUT,'(1X,A,A,A,I3,A)')
     &           ' FIELD: ',CFIELD(JM),' AT LEVEL NUMBER ',
     &           NNIVO(JM),'.'
              ELSEIF
     &         (CXREF(JM).EQ.'SURF'.OR.CXREF(JM).EQ.'SPECSURF') THEN
                WRITE(NULOUT,'(1X,A,A,A)')
     &           ' FIELD: SURFACE ',CFIELD(JM),'.'
              ELSEIF (CXREF(JM).EQ.'P') THEN
                WRITE(UNIT=CLNIV,FMT='(I5)') NNIVO(JM)/100
                WRITE(NULOUT,'(1X,A,A,A,A,A)')
     &           ' FIELD: ',CLNIV,' hPa ',CFIELD(JM),'.'
              ELSEIF (CXREF(JM).EQ.'MSL') THEN
                WRITE(NULOUT,'(1X,A,A,A)')
     &           ' FIELD: MEAN SEA LEVEL ',CFIELD(JM),'.'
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
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLREF,ZLECR(IDEB1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLREF,ZLECR(IDEB2))

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              WRITE(NULOUT,*) ' ----------------------- '
              WRITE(NULOUT,*) ' I  EXPERIENCE FIELDS  I '
              WRITE(NULOUT,*) ' ----------------------- '
              WRITE(NULOUT,*)
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLEXP,ZLECE(IDEB1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLEXP,ZLECE(IDEB2))

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              WRITE(NULOUT,*) ' -------------------------------- '
              WRITE(NULOUT,*) ' I  DIFFERENCE FIELDS (EXP-REF) I '
              WRITE(NULOUT,*) ' -------------------------------- '
              WRITE(NULOUT,*)
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLDIF,ZLECD(IDEB1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLDIF,ZLECD(IDEB2))

            ENDIF

            CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLREF
     &       ,ZLECR,.FALSE.)
            CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLEXP
     &       ,ZLECE,.FALSE.)
            CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLDIF
     &       ,ZLECD,.FALSE.)

          ELSE

!*          2.2.2.2  CASE NRETGP = 0: RETURN IN SPECTRAL SPACE.

            CLDIF=CFIELD(JM)

            CALL FAIENC(IREP,NINIGG,CXREF(JM),NNIVO(JM),CLDIF
     &       ,ZSDIF,.TRUE.)

          ENDIF

        ENDIF

!*      2.3  CASE NNIVO = 0 :
!            READ GRID-POINT FIELDS AND TEST THE DIFFERENCE IF REQUIRED

        IF (NNIVO(JM).EQ.0) THEN

!*        2.3.1  READ THE GRID POINT FIELDS.

!         * REF:
          CALL FACILE(IREP,NINMSH,CXREF(JM),1,CFIELD(JM)
     &     ,ZLECR,.FALSE.)
!         * EXP:
          CALL FACILE(IREP,NINISH,CXREF(JM),1,CFIELD(JM)
     &     ,ZLECE,.FALSE.)

!*        2.3.2  COMPUTE DIFFERENCES AND WRITE OUTPUT FIELDS.

          CLREF='R'//CFIELD(JM)
          CLEXP='E'//CFIELD(JM)
          CLDIF='D'//CFIELD(JM)

          IF (NHTYP.EQ.IHTYP) THEN

            DO JI=1,NGPTOTG
              ZLECD(JI)=ZLECE(JI+ILENE)-ZLECR(JI+ILENR)
            ENDDO

!           For grid point fields (NNIVO=0): only 'D'
!           if NRETGP different from 1 or 2.

            IF(NRETGP.EQ.1.OR.NRETGP.EQ.2) THEN
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLREF,
     &         ZLECR(ISTR),.FALSE.)
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLEXP,
     &         ZLECE(IST),.FALSE.)
            ENDIF
            CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLDIF,ZLECD(1)
     &       ,.FALSE.)

            IF (NRETGP.EQ.2) THEN

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              IF (CXREF(JM).EQ.'SURF') THEN
                WRITE(NULOUT,'(1X,A,A,A)')
     &           ' FIELD: SURFACE ',CFIELD(JM),'.'
              ELSEIF (CXREF(JM).EQ.'PROF') THEN
                WRITE(NULOUT,'(1X,A,A,A)')
     &           ' FIELD: DEEP ',CFIELD(JM),'.'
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
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLREF,ZLECR(ILENR+IDEB1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLREF,ZLECR(ILENR+IDEB2))

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              WRITE(NULOUT,*) ' ----------------------- '
              WRITE(NULOUT,*) ' I  EXPERIENCE FIELDS  I '
              WRITE(NULOUT,*) ' ----------------------- '
              WRITE(NULOUT,*)
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLEXP,ZLECE(ILENE+IDEB1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLEXP,ZLECE(ILENE+IDEB2))

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              WRITE(NULOUT,*) ' -------------------------------- '
              WRITE(NULOUT,*) ' I  DIFFERENCE FIELDS (EXP-REF) I '
              WRITE(NULOUT,*) ' -------------------------------- '
              WRITE(NULOUT,*)
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLDIF,ZLECD(IDEB1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLDIF,ZLECD(IDEB2))

            ENDIF

          ELSEIF ((NHTYP.EQ.0).AND.(NHTYP.NE.IHTYP)) THEN

            ILEN=0
            DO JGL=1,NDGLG
              IGL=JGL+IPLUS
              IF (JGL.GT.NDGLG/2) IGL=NDGLG-JGL+1+IPLUS
              DO JLON=1,NDLON
                ILON=NINT( 1.+REAL(JLON-1)*REAL(INLOPA(IGL))/
     &           REAL(NDLON))
                ILON=1+MOD(ILON-1,INLOPA(IGL))
                ZRDIF(JLON,JGL)=ZLECE(ILON+ILEN+ILENE)
     &           -ZLECR(ILON+ILEN+ILENR)
                ZREXP(JLON,JGL)=ZLECE(ILON+ILEN+ILENE)
                ZRREF(JLON,JGL)=ZLECR(ILON+ILEN+ILENR)
              ENDDO
              ILEN=ILEN+INLOPA(IGL)
            ENDDO

!           For grid point fields (NNIVO=0): only 'D' if NRETGP=0.
            IF(NRETGP.EQ.1.OR.NRETGP.EQ.2) THEN
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLREF,ZRREF(1,1)
     &         ,.FALSE.)
              CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLEXP,ZREXP(1,1)
     &         ,.FALSE.)
            ENDIF
            CALL FAIENC(IREP,NINIGG,CXREF(JM),1,CLDIF,ZRDIF(1,1)
     &       ,.FALSE.)

            IF (NRETGP.EQ.2) THEN

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              IF (CXREF(JM).EQ.'SURF') THEN
                WRITE(NULOUT,'(1X,A,A,A)')
     &           ' FIELD: SURFACE ',CFIELD(JM),'.'
              ELSEIF (CXREF(JM).EQ.'PROF') THEN
                WRITE(NULOUT,'(1X,A,A,A)')
     &           ' FIELD: DEEP ',CFIELD(JM),'.'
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
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLREF,ZRREF(1,IGLN1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLREF,ZRREF(1,IGLN2))

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              WRITE(NULOUT,*) ' ----------------------- '
              WRITE(NULOUT,*) ' I  EXPERIENCE FIELDS  I '
              WRITE(NULOUT,*) ' ----------------------- '
              WRITE(NULOUT,*)
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLEXP,ZREXP(1,IGLN1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLEXP,ZREXP(1,IGLN2))

              WRITE(NULOUT,*)
              WRITE(NULOUT,*)
              WRITE(NULOUT,*) ' -------------------------------- '
              WRITE(NULOUT,*) ' I  DIFFERENCE FIELDS (EXP-REF) I '
              WRITE(NULOUT,*) ' -------------------------------- '
              WRITE(NULOUT,*)
              CALL CPEQMS(0,NDLSM,NDLON,IGLN1,IGLX1,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN1),RLATIG(IGLN1)
     &         ,NSTAGP(IGLN1),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN1),CLDIF,ZRDIF(1,IGLN1))
              CALL CPEQMS(0,NDLSM,NDLON,IGLN2,IGLX2,1,.FALSE.
     &         ,NULOUT,RPI,NLOENG(IGLN2),RLATIG(IGLN2)
     &         ,NSTAGP(IGLN2),NBDYSZ,GELAM,GELAT
     &         ,GM,RW(IGLN2),CLDIF,ZRDIF(1,IGLN2))

            ENDIF

          ENDIF

!*        2.3.3  COMPARE GRID-POINT FIELD IF REQUIRED.
!                - For files with poles, the polar values are not taken
!                  into account.
!                - For this comparison, the type of grid reduction used
!                  is the file one.

          IF (LEQUAL) THEN
            ZDIF=0.
            ILEN=0
            DO JGL=1,NDGLG
              DO JLON=1,INLOPA(JGL)
                ZREXP(JLON,JGL)=ZLECE(JLON+ILEN+ILENE)
                ZRREF(JLON,JGL)=ZLECR(JLON+ILEN+ILENR)
                ZRDIF(JLON,JGL)=ZLECE(JLON+ILEN+ILENE)
     &           -ZLECR(JLON+ILEN+ILENR)
                ZDIF=MAX(ZDIF,ABS(ZRDIF(JLON,JGL)))
              ENDDO
              ILEN=ILEN+INLOPA(JGL)
            ENDDO
            IF (ZDIF.EQ.0.) THEN
              WRITE(NULOUT,FMT='(A8,A20,A14)')
     &         ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE IDENTICAL'
            ELSE
              WRITE(NULOUT,FMT='(A8,A20,A14)')
     &         ' FIELDS ',CXREF(JM)//CFIELD(JM), ' ARE DIFFERENT'
              DO JGL=1,NDGLG
                DO JLON=1,INLOPA(JGL)
                  WRITE(NULOUT,FMT='(A7,I3,A8,I3,3(A5,E13.6))')
     &             ' JGL = ',JGL, ' JLON = ',JLON,
     &             ' E = ',ZREXP(JLON,JGL),' R = ',ZRREF(JLON,JGL),
     &             ' D = ',ZRDIF(JLON,JGL)
                ENDDO
              ENDDO
            ENDIF
          ENDIF

        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       3.    CLOSE FILES.
!              ------------

      CALL LFILAF(IREP,NINIGG,.FALSE.)
      CALL FAIRME(IREP,NINMSH,'UNKNOWN')
      CALL FAIRME(IREP,NINISH,'UNKNOWN')
      CALL FAIRME(IREP,NINIGG,'UNKNOWN')

      RETURN
      END SUBROUTINE CPREP2
