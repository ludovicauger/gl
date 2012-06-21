      SUBROUTINE RDCLIMO(LDEZON,PFIELDE,KGPE,PFIELD,KGP,
     & KFIELDS,CDNAME,KLI,LDMASK)


      USE YOMLUN   , ONLY : NULOUT   ,NULFP01  ,NULFP02  ,NULFP03  ,
     &            NULFP04  ,NULFP05  ,NULFP06  ,NULFP07  ,NULFP08  ,
     &            NULFP09  ,NULFP10  ,NINISH
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSGL
      USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NFPDOM   ,NDOMFP   ,
     &            LFPMOIS
      USE YOMCT0   , ONLY : LELAM    ,CNMEXP
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,
     &            RLONW    ,RLONE    ,NFPSIZEG ,NFPLUX   ,
     &            NFPGUX   ,NFPZONL  ,NFPZONG
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,
     &            RFPMU    ,RFPDX    ,RFPDY    ,NFPMEN   ,NFPLEV   ,
     &            NFPHTYP  ,NFPTTYP  ,NFPQUAD  ,NMFPMAX  ,NFPROTEQ ,
     &            NFPSOTRP ,NFPGIV0  ,FPMUCEN  ,FPLOCEN  ,FPSTRET  ,
     &            FPBETA   ,FPVP00   ,FPLX     ,FPLY     ,FPLONR   ,
     &            FPLATR   ,FPLON0   ,FPLAT0   ,FPRPK    ,LFPMAP   ,
     &            LFPOSBUF
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCST   , ONLY : RPI      ,RDAY
      USE YOMRIP   , ONLY : NINDAT

#ifdef DOC

!**** *RDCLIMO*  - READ OUTPUT CLIMATOLOGY

!     PURPOSE.
!     --------
!        Open output climatology files and read the needed fields
!        In case of a file ARPEGE, poles values are not read.

!**   INTERFACE.
!     ----------
!       *CALL* *RDCLIMO*

!        EXPLICIT ARGUMENTS
!        --------------------
!        LDEZONE: TRUE if ezone reading is necessary
!        PFIELDE: OUTPUT EZONE FIELD  ARRAY
!        KGPE   : NUMBER OF OUTPUT POINTS IN EZONE
!        PFIELD : OUTPUT FIELDS ARRAY
!        KGP    : NUMBER OF OUTPUT POINTS
!        KFIELDS: NUMBER OF OUTPUT FIELDS
!        CDNAME : ARPEGE NAMES OF THE FIELDS TO BE INTERPOLATED
!        KLI    : CLIMATOLOGY OPTION (1 => constant values ;
!                                     2 or 3 => monthly values)
!        LDMASK : logical mask in order to skip fields.

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        g radnoti : 95-02-28: aladin case
!        K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        R. El Khatib : 97-11-07 : cleanups
!        R. El Khatib : 98-02-26 : LFPMOIS
!        R. El Khatib : 98-07-23 : cleanups
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - remove LRPOLE in YOMCT0 and in 'CALL CHIEN'.
!    G. Radnoti   : 98-09-09 : read EZONE arrays
!    R. El Khatib : 98-10-16 : LDMASK (for DM efficiency) ; LFPOSBUF
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      INTEGER, INTENT(IN) :: KGP, KFIELDS, KLI, KGPE
      LOGICAL, INTENT(IN) :: LDEZON, LDMASK(KFIELDS)
      CHARACTER*16, INTENT(IN) :: CDNAME(KFIELDS)
      REAL, INTENT(OUT) :: PFIELD(KGP,KFIELDS)
      REAL, INTENT(OUT) :: PFIELDE(KGPE,KFIELDS)
!     IULFP    : logical unit number of output files
!     IPTR     : pointer of each subdomain in the general output array
!     ZREAL    : field read on a file ARPEGE(/ALADIN), 
!                including poles(/possible extension zone)
!     CLLEC    : name of the frame of an output climate file

      PARAMETER(JPMXXLEV=100,JPMXXLAT=322)

      INTEGER INLOPA(JPMXXLAT),INOZPA(JPMXXLAT)
      INTEGER INLOP((JPOSGL+1)/2), INOZP((JPOSGL+1)/2)
      INTEGER IPTR(NFPDOM), IDATEF(11), IULFP(JPOSDOM)
      INTEGER IDATES(11)

      REAL    ZVALH(0:JPMXXLEV), ZVBH(0:JPMXXLEV)
      REAL    ZSINLA(JPMXXLAT), ZSIN((JPOSGL+1)/2)

      REAL, ALLOCATABLE :: ZREAL(:)

      CHARACTER*16 CLLEC, CLLEC2
      CHARACTER*(15+JPOSLEN) CLFPFN(2)
      CHARACTER*2 CLMONTH(2)
      CHARACTER CLFNISH*13

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------


      IPTR(1)=1
      DO JD=2,NFPDOM
        IPTR(JD)=IPTR(JD-1)+NFPSIZEG(JD-1)
      ENDDO

      IULFP(1)=NULFP01
      IULFP(2)=NULFP02
      IULFP(3)=NULFP03
      IULFP(4)=NULFP04
      IULFP(5)=NULFP05
      IULFP(6)=NULFP06
      IULFP(7)=NULFP07
      IULFP(8)=NULFP08
      IULFP(9)=NULFP09
      IULFP(10)=NULFP10

      DO JI=1, (JPOSGL+1)/2
        INLOP(JI)=0
        INOZP(JI)=0
        ZSIN (JI)=0.
      ENDDO

      ZEPS=EPSILON(1.)*10000.


!*       2. LOOP ON SUBDOMAINS
!           ------------------


      DO JD=1,NFPDOM

!*       2.1 OPEN FILE

        IREP=0
        CLLEC='CLIM.'//CFPDOM(JD)
        ILEN=INDEX(CFPDOM(JD)//' ',' ')-1
        IF (KLI.LE.3) THEN
          CLFPFN(1)='const.clim.'//CFPDOM(JD)(1:ILEN)
        ENDIF
        INBARI=0
        CALL FAITOU(IREP,IULFP(JD),.TRUE.,CLFPFN(1),'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)

!*       2.2 CHECK MONTH AND FILE PARAMETERS WITH POST-PROCESSING VARIABLES


        IF (KLI.GE.2) THEN
          CALL FADIES(IREP,IULFP(JD),IDATEF)
          WRITE(NULOUT,*)
     &     ' YOU READ TARGET CLIMATOLOGIC FIELDS FOR THE MONTH : ',
     &     IDATEF(2)
          IF (LFPMOIS) THEN
              CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
              IUNTIN=NINISH
              CLLEC2='CADRE LECTURE   '
              INBARI=0
              CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &         .TRUE.,1,1,INBARI,CLLEC2)
              CALL LFIMST(IREP,IUNTIN,.FALSE.)
              CALL FADIES(IREP,IUNTIN,IDATES)
              CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
              WRITE(NULOUT,*) ' MONTH OF THE FILE : ',IDATEF(2)
              IF (IDATEF(2).NE.IDATES(2)) THEN
                WRITE(NULOUT,*)
     &          'TARGET CLIM. AND INITIAL FILE DISAGREE ON MONTH'
                CALL ABOR1('RDCLIMO : ABOR1 CALLED')
              ENDIF
          ELSE 
            IMOI=NMM(NINDAT)
            WRITE(NULOUT,*) ' MONTH OF THE MODEL : ',IMOI
            IF (IDATEF(2).NE.IMOI) THEN
              WRITE(NULOUT,*) 
     &        'TARGET CLIMATOLOGY AND MODEL DISAGREE ON MONTH'
              CALL ABOR1('RDCLIMO : ABOR1 CALLED')
            ENDIF
          ENDIF 
        ENDIF

        IF (CFPFMT.EQ.'GAUSS'.OR.(.NOT.LELAM.AND.CFPFMT.EQ.'MODEL')) 
     &   THEN
          CALL CHIEN(CLLEC,NFPTTYP,FPMUCEN,FPLOCEN,FPSTRET,
     &     NFPMAX(1),NLAT(1),NLON(1),NFPRGRI,NFPMEN,RFPMU,
     &     NFPHTYP,NFPLEV,FPVP00,FPVALH,FPVBH,NFPQUAD,
     &     -1,1,NLAT(1),ZEPS,LLFICP,NULOUT)
          ILENZ = NLON(1)*(NLAT(1)+2)
        ELSEIF (CFPFMT.EQ.'LELAM'.OR.
     &   (LELAM.AND.CFPFMT.EQ.'MODEL')) THEN
          ZSIN (1)  = REAL(NFPROTEQ)
          ZSIN (2)  = FPLONR*RPI/180.
          ZSIN (3)  = FPLATR*RPI/180.
          ZSIN (4)  = RLONW(1)*RPI/180.
          ZSIN (5)  = RLATS(1)*RPI/180.
          ZSIN (6)  = RLONE(1)*RPI/180.
          ZSIN (7)  = RLATN(1)*RPI/180.
          ZSIN (8)  = FPLON0*RPI/180.
          ZSIN (9)  = FPLAT0*RPI/180.
          ZSIN (10) = FPRPK
          ZSIN (11) = REAL(NFPSOTRP)
          ZSIN (12) = REAL(NFPGIV0)
          ZSIN (13) = FPLX
          ZSIN (14) = FPLY
          ZSIN (15) = RFPDX(1)
          ZSIN (16) = RFPDY(1)
          ZSIN (17) = 2.*RPI/FPLX
          ZSIN (18) = 2.*RPI/FPLY
          INSMAX=MIN(NMFPMAX,NFPMAX(1))
          ISTRON=MIN(INSMAX-1,10)
          INLOP  (1)  = ISTRON
          INLOP  (2)  = NDOMFP
          INLOP  (3)  = 1
          INLOP  (4)  = NFPLUX
          INLOP  (5)  = 1
          INLOP  (6)  = NFPGUX
          INLOP  (7)  = NFPZONL
          INLOP  (8)  = NFPZONG
          ZBETA=FPBETA*RPI/180.
          CALL ECHIEN(CLLEC,IULFP(JD),NMFPMAX,LFPMAP,NFPMAX(1),NLAT(1),
     &     NLON(1),INLOP,INOZP,ZSIN,ZBETA,NFPLEV,FPVP00,
     &     FPVALH,FPVBH,-3,ZEPS,NULOUT)
          CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRUN,
     &                INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,
     &                ZVALH,ZVBH,.FALSE.)
          ILENZ=INLATI*INXLON 
        ELSEIF (CFPFMT.EQ.'LALON') THEN
          ZSIN (1)  = REAL(NFPROTEQ)
          ZSIN (2)  = FPLONR*RPI/180.
          ZSIN (3)  = FPLATR*RPI/180.
          ZSIN (4)  = RLONW(JD)*RPI/180.
          ZSIN (5)  = RLATS(JD)*RPI/180.
          ZSIN (6)  = RLONE(JD)*RPI/180.
          ZSIN (7)  = RLATN(JD)*RPI/180.
          ZSIN (8)  = FPLON0*RPI/180.
          ZSIN (9)  = FPLAT0*RPI/180.
          ZSIN (10) = FPRPK
          ZSIN (11) = REAL(NFPSOTRP)
          ZSIN (12) = REAL(NFPGIV0)
          ZSIN (13) = FPLX
          ZSIN (14) = FPLY
          ZSIN (15) = RFPDX(JD)
          ZSIN (16) = RFPDY(JD)
          ZSIN (17) = 0.
          ZSIN (18) = 0.
          INLOP  (1)  = 10 ! arbitrary value
          INLOP  (2)  = NDOMFP
          INLOP  (3)  = 1
          INLOP  (4)  = NLON(JD)
          INLOP  (5)  = 1
          INLOP  (6)  = NLAT(JD)
          INLOP  (7)  = NFPZONL
          INLOP  (8)  = NFPZONG
          ITRONC=2
          ZBETA=FPBETA*RPI/180.
          CALL ECHIEN(CLLEC,IULFP(JD),NFPMAX(JD),.TRUE.,ITRONC,
     &     NLAT(JD),NLON(JD),INLOP,INOZP,ZSIN,ZBETA,NFPLEV,
     &     FPVP00,FPVALH,FPVBH,-3,ZEPS,NULOUT)
          CALL FACIES(CLLEC,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRUN,
     &                INLATI,INXLON,INLOPA,INOZPA,ZSINLA,INIVER,ZREF,
     &                ZVALH,ZVBH,.FALSE.)
          ILENZ=INLATI*INXLON
        ELSE
          CALL ABOR1('INTERNAL ERROR CFPFMT')
        ENDIF

!*       2.3 DIAGNOSTICS ON FILE

        CALL LFIMST(IREP,IULFP(JD),.FALSE.)
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IULFP(JD),.FALSE.)
        ENDIF

!*       2.4 READ FIELDS

        ALLOCATE(ZREAL(ILENZ))
        DO JFLD=1,KFIELDS

          IF (LDMASK(JFLD)) THEN
            WRITE(NULOUT,FMT='('' OUTPUT '',A16,
     &       '' SKIPPED BY MYPROC '')') CDNAME(JFLD)
            CYCLE
          ELSE
            WRITE(NULOUT,FMT='('' OUTPUT '',A16,
     &       '' READ FROM ARPEGE/ALADIN CLIMATE FILE '',A7)')
     &       CDNAME(JFLD), CFPDOM(JD)
          ENDIF

          CALL FACILE(IREP,IULFP(JD),CDNAME(JFLD)(1:4),1,
     &     CDNAME(JFLD)(5:16),ZREAL,.FALSE.)

          IF (CFPFMT.EQ.'GAUSS'.OR.
     &        (.NOT.LELAM.AND.CFPFMT.EQ.'MODEL')) THEN
!           Gaussian grid
            IF (LLFICP) THEN
!             forget the poles
              IOFF=NFPRGRI(1)
            ELSE
!             straight copy
              IOFF=0
            ENDIF
            DO JI=1,KGP
              PFIELD(JI,JFLD)=ZREAL(JI+IOFF)
            ENDDO
          ELSE
!           Limited area grid            
!           Select the "core" area  from the "extension" : 
            IF (CFPFMT.EQ.'LALON') THEN
              IXLAT=NLAT(JD)
              IXLON=NLON(JD)
            ELSE
              IF (LFPOSBUF) THEN
                IXLAT=NFPGUX
                IXLON=NFPLUX
              ELSE
                IXLAT=NLAT(JD)
                IXLON=NLON(JD)
              ENDIF
            ENDIF
            ISTCI=0
            ISTAE=0
            DO JFPGL=1,IXLAT
              DO JFPLON=1,IXLON
                PFIELD(ISTCI+JFPLON+IPTR(JD)-1,JFLD)=ZREAL(ISTAE+JFPLON)
              ENDDO
              ISTAE=ISTAE+NLON(JD)
              ISTCI=ISTCI+IXLON
            ENDDO
!           Select the extension
            IF (LDEZON) THEN
              IND1=1
              DO JFPGL=1,NLAT(1)
                ISTART=1+NFPLUX*MIN(1,NFPGUX/JFPGL)
                DO JFPLON=ISTART,NLON(1)
                  IND=(JFPGL-1)*NLON(1)+JFPLON
                  PFIELDE(IND1,JFLD)=ZREAL(IND)
                  IND1=IND1+1
                ENDDO
              ENDDO   
            ENDIF
          ENDIF

        ENDDO
        DEALLOCATE(ZREAL)

!*       2.5 CLOSE FILE

        CALL FAIRME(IREP,IULFP(JD),'UNKNOWN')


      ENDDO

      RETURN
      END SUBROUTINE RDCLIMO
