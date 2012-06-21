      SUBROUTINE SUFPDYN(KTFPP,KTFPH,KTFPTH,KTFPPV,KTFPS,K2FPB,
     &                   KOFPP,KOFPH,KOFPTH,KOFPPV,KOFPS,
     &                   KAFPP,KAFPH,KAFPT,KAFPV,KAFPS,KA2FP,
     &                   KCPFP,KCHFP,KCTFP,KCVFP,KCSFP,KC2FP,
     &                   KPFP,KHFP,KTFP,KVFP,KSFP,
     &                   KIPFP,KIHFP,KITFP,KIVFP,KISFP,KI2FP,
     &                   LDNOFIL,CDYFILE)


      USE YOMLUN   , ONLY : NULNAM   ,NULERR
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSLE   ,JPOS3DF  ,
     &            JPOS2DF
      USE YOMAFN   , ONLY : C1NAM3   ,C1NAM2   ,MNAM3DS  ,MNAM2DS
      USE YOMFPC   , ONLY : CFPDOM   ,CFP3DF   ,CFP2DF   ,C1FP3DF  ,
     &            C1FP2DF  ,MFP3DF   ,MFP2DF   ,NFPDOM   ,NFP3DF   ,
     &            NFP2DF   ,NFP3P    ,NFP3H    ,NFP3TH   ,NFP3PV   ,
     &            NFP3S
      USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUFPDYN*  - INITIALIZE REQUESTS ON DYNAMICS

!     PURPOSE.
!     --------
!        INITIALIZE DYNAMIC PART OF COMMON BLOCKS YOMFP4 AND PTRFP4, WHICH
!        CONTAIN THE REQUESTS OR POST-PROCESSING AT A GIVEN TIME STEP.
!        IN THIS ROUTINE, WE CONSIDER THAT FOR A GIVEN LEVEL TYPE, ALL THE
!        FIELDS ARE POST-PROCESSED AT ALL LEVELS AND FOR ALL SUBDOMAINS.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDYN*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KTFPP  : total number of fields in P levels
!           KTFPH  : total number of fields in H levels
!           KTFPTH : total number of fields in THETA levels
!           KTFPPV : total number of fields in PV levels
!           KTFPS  : total number of fields in eta levels

!           K2FPB : total number of 2D fields (dynamics)

!           KOFPP  : total number of P levels for each field
!           KOFPH  : total number of H levels for each field
!           KOFPTH : total number of THETA levels for each field
!           KOFPPV : total number of PV levels for each field
!           KOFPS  : total number of eta levels for each field

!           KAFPP  : total number of subdomains for each P level of each field
!           KAFPH  : total number of subdomains for each H level of each field
!           KAFPT  : total number of subdomains for each TH level of each field
!           KAFPV  : total number of subdomains for each PV level of each field
!           KAFPS  : total number of subdomains for each eta level of each field

!           KA2FP : total number of subdomains for each 2D field

!           KCPFP : field pointers in P levels
!           KCHFP : field pointers in H levels
!           KCTFP : field pointers in THETA levels
!           KCVFP : field pointers in PV levels
!           KCSFP : field pointers in eta levels

!           KC2FP : 2-D field pointers

!           KPFP : P levels per field
!           KHFP : H levels per field
!           KTFP : THETA levels per field
!           KVFP : PV levels per field
!           KSFP : eta levels per field

!           KIPFP : subdomain index for each P level of each field
!           KIHFP : subdomain index for each H level of each field
!           KITFP : subdomain index for each THETA level of each field
!           KIVFP : subdomain index for each PV level of each field
!           KISFP : subdomain index for each eta level of each field

!           KI2FP : subdomain index for each 2D field

!           LDNOFIL : .TRUE. if no control file
!           CDYFILE : control file name

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!        K. YESSAD (97-09-03): cleaning for cy18. Removal of variables
!          M1NAM3 and M1NAM2 (which disappear), replace them by MNAM3DS
!          and MNAM2DS. Consequence of the removal of the instructions
!          'EQUIVALENCE' in YOMAFN. 
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      CHARACTER*120 CDYFILE
      INTEGER KCPFP(NFP3DF),KCHFP(NFP3DF),KCTFP(NFP3DF),
     &        KCVFP(NFP3DF),KCSFP(NFP3DF),KC2FP(NFP2DF)
      INTEGER KOFPP(NFP3DF), KOFPH(NFP3DF), KOFPTH(NFP3DF),
     &        KOFPPV(NFP3DF), KOFPS(NFP3DF)
      INTEGER KAFPP(NFP3P,NFP3DF), KAFPH(NFP3H,NFP3DF),
     &        KAFPT(NFP3TH,NFP3DF) ,KAFPV(NFP3PV,NFP3DF),
     &        KAFPS(NFP3S,NFP3DF) ,KA2FP(NFP2DF)
      INTEGER KIPFP(NFPDOM,NFP3P,NFP3DF), KIHFP(NFPDOM,NFP3H,NFP3DF),
     &        KITFP(NFPDOM,NFP3TH,NFP3DF), KIVFP(NFPDOM,NFP3PV,NFP3DF),
     &        KISFP(NFPDOM,NFP3S,NFP3DF), KI2FP(NFPDOM,NFP2DF)

      INTEGER KPFP(NFP3P,NFP3DF),KHFP(NFP3H,NFP3DF),KTFP(NFP3TH,NFP3DF)
      INTEGER KVFP(NFP3PV,NFP3DF), KSFP(NFP3S,NFP3DF)

      CHARACTER*39 CLNOTE
      CHARACTER*16 CL2DF(JPOS2DF)
      CHARACTER*((JPOSDOM*(JPOSLEN+1))-1) CLD2DF(JPOS2DF)
      NAMELIST/NAMFPDY2/CL2DF,CLD2DF
      CHARACTER*12 CL3DF(JPOS3DF)
      INTEGER IL3DF(JPOSLE,JPOS3DF), ILEV3(JPOS3DF)
      CHARACTER*((JPOSDOM*(JPOSLEN+1))-1) CLD3DF(JPOSLE,JPOS3DF)
#include "namfpdyp.h"
#include "namfpdyh.h"
#include "namfpdyt.h"
#include "namfpdyv.h"
#include "namfpdys.h"


!*       1. INITIALIZE REQUESTS IF NO POST-PROCESSING CONTROL FILE
!           ------------------------------------------------------

      IXD=JPOSDOM
      IF (LDNOFIL) THEN

!        Post-processing on P levels :
        KTFPP=NFP3DF
        DO JFLD=1,KTFPP
          IF (LECMWF) THEN
            KCPFP(JFLD)=ISRCHEQ(JPOS3DF,MNAM3DS,1,MFP3DF(JFLD))
          ELSE
            KCPFP(JFLD)=((INDEX(C1NAM3,CFP3DF(JFLD))-1)/12)+1
          ENDIF
          KOFPP(JFLD)=NFP3P
        ENDDO
        DO JFLD=1,KTFPP
          DO JLEV=1,KOFPP(JFLD)
            KPFP(JLEV,JFLD)=JLEV
            KAFPP(JLEV,JFLD)=NFPDOM
          ENDDO
        ENDDO
        DO JFLD=1,KTFPP
          DO JLEV=1,KOFPP(JFLD)
            DO JDOM=1,KAFPP(JLEV,JFLD)
              KIPFP(JDOM,JLEV,JFLD)=JDOM
            ENDDO
          ENDDO
        ENDDO

!        Post-processing on H levels :
        KTFPH=NFP3DF
        DO JFLD=1,KTFPH
          IF (LECMWF) THEN
            KCHFP(JFLD)=ISRCHEQ(JPOS3DF,MNAM3DS,1,MFP3DF(JFLD))
          ELSE
            KCHFP(JFLD)=((INDEX(C1NAM3,CFP3DF(JFLD))-1)/12)+1
          ENDIF
          KOFPH(JFLD)=NFP3H
        ENDDO
        DO JFLD=1,KTFPH
          DO JLEV=1,KOFPH(JFLD)
            KHFP(JLEV,JFLD)=JLEV
            KAFPH(JLEV,JFLD)=NFPDOM
          ENDDO
        ENDDO
        DO JFLD=1,KTFPH
          DO JLEV=1,KOFPH(JFLD)
            DO JDOM=1,KAFPH(JLEV,JFLD)
              KIHFP(JDOM,JLEV,JFLD)=JDOM
            ENDDO
          ENDDO
        ENDDO

!        Post-processing on TH levels :
        KTFPTH=NFP3DF
        DO JFLD=1,KTFPTH
          IF (LECMWF) THEN
            KCTFP(JFLD)=ISRCHEQ(JPOS3DF,MNAM3DS,1,MFP3DF(JFLD))
          ELSE
            KCTFP(JFLD)=((INDEX(C1NAM3,CFP3DF(JFLD))-1)/12)+1
          ENDIF
          KOFPTH(JFLD)=NFP3TH
        ENDDO
        DO JFLD=1,KTFPTH
          DO JLEV=1,KOFPTH(JFLD)
            KTFP(JLEV,JFLD)=JLEV
            KAFPT(JLEV,JFLD)=NFPDOM
          ENDDO
        ENDDO
        DO JFLD=1,KTFPTH
          DO JLEV=1,KOFPTH(JFLD)
            DO JDOM=1,KAFPT(JLEV,JFLD)
              KITFP(JDOM,JLEV,JFLD)=JDOM
            ENDDO
          ENDDO
        ENDDO

!        Post-processing on PV levels :
        KTFPPV=NFP3DF
        DO JFLD=1,KTFPPV
          IF (LECMWF) THEN
            KCVFP(JFLD)=ISRCHEQ(JPOS3DF,MNAM3DS,1,MFP3DF(JFLD))
          ELSE
            KCVFP(JFLD)=((INDEX(C1NAM3,CFP3DF(JFLD))-1)/12)+1
          ENDIF
          KOFPPV(JFLD)=NFP3PV
        ENDDO
        DO JFLD=1,KTFPPV
          DO JLEV=1,KOFPPV(JFLD)
            KVFP(JLEV,JFLD)=JLEV
            KAFPV(JLEV,JFLD)=NFPDOM
          ENDDO
        ENDDO
        DO JFLD=1,KTFPPV
          DO JLEV=1,KOFPPV(JFLD)
            DO JDOM=1,KAFPV(JLEV,JFLD)
              KIVFP(JDOM,JLEV,JFLD)=JDOM
            ENDDO
          ENDDO
        ENDDO

!        Post-processing on eta levels :
        KTFPS=NFP3DF
        DO JFLD=1,KTFPS
          IF (LECMWF) THEN
            KCSFP(JFLD)=ISRCHEQ(JPOS3DF,MNAM3DS,1,MFP3DF(JFLD))
          ELSE
            KCSFP(JFLD)=((INDEX(C1NAM3,CFP3DF(JFLD))-1)/12)+1
          ENDIF
          KOFPS(JFLD)=NFP3S
        ENDDO
        DO JFLD=1,KTFPS
          DO JLEV=1,KOFPS(JFLD)
            KSFP(JLEV,JFLD)=JLEV
            KAFPS(JLEV,JFLD)=NFPDOM
          ENDDO
        ENDDO
        DO JFLD=1,KTFPS
          DO JLEV=1,KOFPS(JFLD)
            DO JDOM=1,KAFPS(JLEV,JFLD)
              KISFP(JDOM,JLEV,JFLD)=JDOM
            ENDDO
          ENDDO
        ENDDO

!        Post-processing on 2D fields :
        K2FPB=NFP2DF
        DO JFLD=1,K2FPB
          IF (LECMWF) THEN
            KC2FP(JFLD)=ISRCHEQ(JPOS2DF,MNAM2DS,1,MFP2DF(JFLD))
          ELSE
            KC2FP(JFLD)=((INDEX(C1NAM2,CFP2DF(JFLD))-1)/16)+1
          ENDIF
          KA2FP(JFLD)=NFPDOM
        ENDDO
        DO JFLD=1,K2FPB
          DO JDOM=1,KA2FP(JFLD)
            KI2FP(JDOM,JFLD)=JDOM
          ENDDO
        ENDDO


!*       2. INITIALIZE REQUESTS IF POST-PROCESSING CONTROL FILE
!           ---------------------------------------------------

      ELSE
        CLOSE(NULNAM)
        OPEN(NULNAM,FILE=CDYFILE)

!        Post-processing on 2D fields :

        DO J=1,JPOS2DF
          CL2DF(J)=' '
          CLD2DF(J)=' '
        ENDDO

        CALL POSNAM(NULNAM,'NAMFPDY2')
        READ(NULNAM,NAMFPDY2)

        DO J=1, JPOS2DF
          IF (CL2DF(J).EQ.' ') GO TO 213
        ENDDO
 213    CONTINUE
        I2DF=J-1

        IERR=0
        DO J=1, I2DF
          I=INDEX(C1FP2DF,CL2DF(J))
          IF (I.EQ.0) THEN
            WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN FIELD '',A16)') CL2DF(J)
            WRITE(NULERR,*) CLNOTE
            IERR=IERR+1
          ENDIF
        ENDDO
        IF (IERR.GT.0) CALL ABOR1('SUFPDYN: ABOR1 CALLED')

        K2FPB=I2DF
        DO JFLD=1,K2FPB
          KC2FP(JFLD)=((INDEX(C1NAM2,CL2DF(JFLD))-1)/16)+1
        ENDDO
        IF (I2DF.GT.0) THEN
          IDIM=JPOS2DF
          CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLD2DF,IDIM,I2DF,KA2FP,KI2FP)
        ENDIF


!        Post-processing on 3D fields :
        DO JSCAN=1,5

          DO J=1,JPOS3DF
            CL3DF(J)=' '
          ENDDO
          DO JF=1,JPOS3DF
            DO JL=1,JPOSLE
              IL3DF(JL,JF)=0
              CLD3DF(JL,JF)=' '
            ENDDO
          ENDDO

          IF (JSCAN.EQ.1) THEN
            CALL POSNAM(NULNAM,'NAMFPDYP')
            READ(NULNAM,NAMFPDYP)
          ELSEIF (JSCAN.EQ.2) THEN
            CALL POSNAM(NULNAM,'NAMFPDYH')
            READ(NULNAM,NAMFPDYH)
          ELSEIF (JSCAN.EQ.3) THEN
            CALL POSNAM(NULNAM,'NAMFPDYT')
            READ(NULNAM,NAMFPDYT)
          ELSEIF (JSCAN.EQ.4) THEN
            CALL POSNAM(NULNAM,'NAMFPDYV')
            READ(NULNAM,NAMFPDYV)
          ELSEIF (JSCAN.EQ.5) THEN
            CALL POSNAM(NULNAM,'NAMFPDYS')
            READ(NULNAM,NAMFPDYS)
          ENDIF

          DO J=1, JPOS3DF
            IF (CL3DF(J).EQ.' ') GO TO 2232
          ENDDO
 2232     CONTINUE
          I3DF=J-1

          DO JF=1, I3DF
            DO JL=1, JPOSLE
              IF (IL3DF(JL,JF).LE.0) GO TO 2243
            ENDDO
 2243       CONTINUE
            ILEV3(JF)=JL-1
          ENDDO

          IERR=0
          DO J=1, I3DF

            I=INDEX(C1FP3DF,CL3DF(J))
            IF (I.EQ.0) THEN
              WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN FIELD '',A12)') 
     &         CL3DF(J)
              WRITE(NULERR,*) CLNOTE
              IERR=IERR+1
            ENDIF
            IF (JSCAN.EQ.1) THEN
              IF (ILEV3(J).GT.NFP3P) THEN
                WRITE(UNIT=CLNOTE,FMT='('' TOO MUCH PRESSURE 
     &           LEVELS '')')
                WRITE(NULERR,*) CLNOTE
                IERR=IERR+1
              ENDIF
              DO JL=1,ILEV3(J)
                IF (IL3DF(JL,J).GT.NFP3P) THEN
                  WRITE(UNIT=CLNOTE,FMT='(''PRESSURE INDEX RANGE 
     &             ERROR'')')
                  WRITE(NULERR,*) CLNOTE
                  IERR=IERR+1
                ENDIF
              ENDDO
            ELSEIF (JSCAN.EQ.2) THEN
              IF (ILEV3(J).GT.NFP3H) THEN
                WRITE(UNIT=CLNOTE,FMT='('' TOO MUCH HEIGHT LEVELS '')')
                WRITE(NULERR,*) CLNOTE
                IERR=IERR+1
              ENDIF
              DO JL=1,ILEV3(J)
                IF (IL3DF(JL,J).GT.NFP3H) THEN
                  WRITE(UNIT=CLNOTE,FMT='('' HEIGHT INDEX RANGE 
     &             ERROR '')')
                  WRITE(NULERR,*) CLNOTE
                  IERR=IERR+1
                ENDIF
              ENDDO
            ELSEIF (JSCAN.EQ.3) THEN
              IF (ILEV3(J).GT.NFP3TH) THEN
                WRITE(UNIT=CLNOTE,FMT='('' TOO MUCH THETA LEVELS '')')
                WRITE(NULERR,*) CLNOTE
                IERR=IERR+1
              ENDIF
              DO JL=1,ILEV3(J)
                IF (IL3DF(JL,J).GT.NFP3TH) THEN
                  WRITE(UNIT=CLNOTE,FMT='('' THETA INDEX RANGE 
     &             ERROR '')')
                  WRITE(NULERR,*) CLNOTE
                  IERR=IERR+1
                ENDIF
              ENDDO
            ELSEIF (JSCAN.EQ.4) THEN
              IF (ILEV3(J).GT.NFP3PV) THEN
                WRITE(UNIT=CLNOTE,FMT='('' TOO MUCH PV LEVELS '')')
                WRITE(NULERR,*) CLNOTE
                IERR=IERR+1
              ENDIF
              DO JL=1,ILEV3(J)
                IF (IL3DF(JL,J).GT.NFP3PV) THEN
                  WRITE(UNIT=CLNOTE,FMT='('' PV INDEX RANGE ERROR '')')
                  WRITE(NULERR,*) CLNOTE
                  IERR=IERR+1
                ENDIF
              ENDDO
            ELSEIF (JSCAN.EQ.5) THEN
              IF (ILEV3(J).GT.NFP3S) THEN
                WRITE(UNIT=CLNOTE,FMT='('' TOO MUCH ETA LEVELS '')')
                WRITE(NULERR,*) CLNOTE
                IERR=IERR+1
              ENDIF
              DO JL=1,ILEV3(J)
                IF (IL3DF(JL,J).GT.NFP3S) THEN
                  WRITE(UNIT=CLNOTE,FMT='('' ETA INDEX RANGE ERROR '')')
                  WRITE(NULERR,*) CLNOTE
                  IERR=IERR+1
                ENDIF
              ENDDO
            ENDIF

          ENDDO
          IF (IERR.GT.0) CALL ABOR1('SUFPDYN: ABOR1 CALLED')

          IDIM=JPOSLE
          IF (JSCAN.EQ.1) THEN
            KTFPP=I3DF
            DO JFLD=1,KTFPP
              KCPFP(JFLD)=((INDEX(C1NAM3,CL3DF(JFLD))-1)/12)+1
              KOFPP(JFLD)=ILEV3(JFLD)
              IF (KOFPP(JFLD).GT.0) THEN
                CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLD3DF(1,JFLD),IDIM,
     &           KOFPP(JFLD),KAFPP(1,JFLD),KIPFP(1,1,JFLD))
              ENDIF
              DO JLEV=1,KOFPP(JFLD)
                KPFP(JLEV,JFLD)=IL3DF(JLEV,JFLD)
              ENDDO
            ENDDO
          ELSEIF (JSCAN.EQ.2) THEN
            KTFPH=I3DF
            DO JFLD=1,KTFPH
              KCHFP(JFLD)=((INDEX(C1NAM3,CL3DF(JFLD))-1)/12)+1
              KOFPH(JFLD)=ILEV3(JFLD)
              IF (KOFPH(JFLD).GT.0) THEN
                CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLD3DF(1,JFLD),IDIM,
     &           KOFPH(JFLD),KAFPH(1,JFLD),KIHFP(1,1,JFLD))
              ENDIF
              DO JLEV=1,KOFPH(JFLD)
                KHFP(JLEV,JFLD)=IL3DF(JLEV,JFLD)
              ENDDO
            ENDDO
          ELSEIF (JSCAN.EQ.3) THEN
            KTFPTH=I3DF
            DO JFLD=1,KTFPTH
              KCTFP(JFLD)=((INDEX(C1NAM3,CL3DF(JFLD))-1)/12)+1
              KOFPTH(JFLD)=ILEV3(JFLD)
              IF (KOFPTH(JFLD).GT.0) THEN
                CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLD3DF(1,JFLD),IDIM,
     &           KOFPTH(JFLD),KAFPT(1,JFLD),KITFP(1,1,JFLD))
              ENDIF
              DO JLEV=1,KOFPTH(JFLD)
                KTFP(JLEV,JFLD)=IL3DF(JLEV,JFLD)
              ENDDO
            ENDDO
          ELSEIF (JSCAN.EQ.4) THEN
            KTFPPV=I3DF
            DO JFLD=1,KTFPPV
              KCVFP(JFLD)=((INDEX(C1NAM3,CL3DF(JFLD))-1)/12)+1
              KOFPPV(JFLD)=ILEV3(JFLD)
              IF (KOFPPV(JFLD).GT.0) THEN
                CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLD3DF(1,JFLD),IDIM,
     &           KOFPPV(JFLD),KAFPV(1,JFLD),KIVFP(1,1,JFLD))
              ENDIF
              DO JLEV=1,KOFPPV(JFLD)
                KVFP(JLEV,JFLD)=IL3DF(JLEV,JFLD)
              ENDDO
            ENDDO
          ELSEIF (JSCAN.EQ.5) THEN
            KTFPS=I3DF
            DO JFLD=1,KTFPS
              KCSFP(JFLD)=((INDEX(C1NAM3,CL3DF(JFLD))-1)/12)+1
              KOFPS(JFLD)=ILEV3(JFLD)
              IF (KOFPS(JFLD).GT.0) THEN
                CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLD3DF(1,JFLD),IDIM,
     &           KOFPS(JFLD),KAFPS(1,JFLD),KISFP(1,1,JFLD))
              ENDIF
              DO JLEV=1,KOFPS(JFLD)
                KSFP(JLEV,JFLD)=IL3DF(JLEV,JFLD)
              ENDDO
            ENDDO
          ENDIF

        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE SUFPDYN
