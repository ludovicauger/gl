      SUBROUTINE SUFPPHY(KPHYFPB,KCPHYFP,KAPHYFP,KIPHYFP,
     &                   KCFUFPB,KCCFUFP,KACFUFP,KICFUFP,
     &                   KXFUFPB,KCXFUFP,KAXFUFP,KIXFUFP,
     &                   LDNOFIL,CDYFILE)


      USE YOMLUN   , ONLY : NULNAM   ,NULERR
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSPHY  ,JPOSCFU  ,
     &            JPOSXFU
      USE YOMAFN   , ONLY : C1NAMP   ,C1NAMC   ,C1NAMX
      USE YOMFPC   , ONLY : CFPDOM   ,CFPPHY   ,CFPCFU   ,CFPXFU   ,
     &            C1FPPHY  ,C1FPCFU  ,C1FPXFU  ,NFPDOM   ,NFPPHY   ,
     &            NFPCFU   ,NFPXFU

#ifdef DOC

!**** *SUFPPHY*  - INITIALIZE REQUESTS ON PHYSICS

!     PURPOSE.
!     --------
!        INITIALIZE PHYSIC PART OF COMMON BLOCKS YOMFP4 AND PTRFP4, WHICH
!        CONTAIN THE REQUESTS OR POST-PROCESSING AT A GIVEN TIME STEP.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KPHYFPB : number of physical fields
!           KCPHYFP : field pointers of physics
!           KAPHYFP : number of subdomains for each physical field
!           KIPHYFP : subdomain index for each physical field

!           KCFUFPB : number of cumulated fluxes
!           KCCFUFP : field pointers of cum. fluxes
!           KACFUFP : number of subdomains for each cumulated flux
!           KICFUFP : subdomain index for each cumulated flux

!           KXFUFPB : number of instantaneous fluxes
!           KCXFUFP : field pointers of inst. fluxes
!           KAXFUFP : number of subdomains for each instantaneous flux
!           KIXFUFP : subdomain index for each instantaneous flux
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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER KCPHYFP(NFPPHY),KCCFUFP(NFPCFU),KCXFUFP(NFPXFU)
      INTEGER KAPHYFP(NFPPHY),KACFUFP(NFPCFU),KAXFUFP(NFPXFU)
      INTEGER KIPHYFP(NFPDOM,NFPPHY),
     &        KICFUFP(NFPDOM,NFPCFU),KIXFUFP(NFPDOM,NFPXFU)
      CHARACTER*120 CDYFILE

      CHARACTER*16 CLPHY(JPOSPHY), CLCFU(JPOSCFU), CLXFU(JPOSXFU)
      CHARACTER*((JPOSDOM*(JPOSLEN+1))-1)
     &            CLDPHY(JPOSPHY), CLDCFU(JPOSCFU), CLDXFU(JPOSXFU)
      CHARACTER*39 CLNOTE
#include "namfpphy.h"

!*       1. INITIALIZE REQUESTS IF NO POST-PROCESSING CONTROL FILE
!           ------------------------------------------------------

      IXD=JPOSDOM
      IF (LDNOFIL) THEN

!        Post-processing on physics :
        KPHYFPB=NFPPHY
        DO JFLD=1,KPHYFPB
          KCPHYFP(JFLD)=((INDEX(C1NAMP,CFPPHY(JFLD))-1)/16)+1
          KAPHYFP(JFLD)=NFPDOM
        ENDDO
        DO JFLD=1,KPHYFPB
          DO JDOM=1,KAPHYFP(JFLD)
            KIPHYFP(JDOM,JFLD)=JDOM
          ENDDO
        ENDDO

!        Post-processing on cumulated fluxes :
        KCFUFPB=NFPCFU
        DO JFLD=1,KCFUFPB
          KCCFUFP(JFLD)=((INDEX(C1NAMC,CFPCFU(JFLD))-1)/16)+1
          KACFUFP(JFLD)=NFPDOM
        ENDDO
        DO JFLD=1,KCFUFPB
          DO JDOM=1,KACFUFP(JFLD)
            KICFUFP(JDOM,JFLD)=JDOM
          ENDDO
        ENDDO

!        Post-processing on instantaneous fluxes :
        KXFUFPB=NFPXFU
        DO JFLD=1,KXFUFPB
          KCXFUFP(JFLD)=((INDEX(C1NAMX,CFPXFU(JFLD))-1)/16)+1
          KAXFUFP(JFLD)=NFPDOM
        ENDDO
        DO JFLD=1,KXFUFPB
          DO JDOM=1,KAXFUFP(JFLD)
            KIXFUFP(JDOM,JFLD)=JDOM
          ENDDO
        ENDDO


!*       2. INITIALIZE REQUESTS IF POST-PROCESSING CONTROL FILE
!           ---------------------------------------------------

      ELSE
        DO J=1,JPOSPHY
          CLPHY(J)=' '
          CLDPHY(J)=' '
        ENDDO
        DO J=1,JPOSCFU
          CLCFU(J)=' '
          CLDCFU(J)=' '
        ENDDO
        DO J=1,JPOSXFU
          CLXFU(J)=' '
          CLDXFU(J)=' '
        ENDDO

        CLOSE(NULNAM)
        OPEN(NULNAM,FILE=CDYFILE)
        CALL POSNAM(NULNAM,'NAMFPPHY')
        READ(NULNAM,NAMFPPHY)

        DO J=1, JPOSPHY
          IF (CLPHY(J).EQ.' ') GO TO 306
        ENDDO
 306    CONTINUE
        IPHY=J-1
        DO J=1, JPOSCFU
          IF (CLCFU(J).EQ.' ') GO TO 307
        ENDDO
 307    CONTINUE
        ICFU=J-1
        DO J=1, JPOSXFU
          IF (CLXFU(J).EQ.' ') GO TO 308
        ENDDO
 308    CONTINUE
        IXFU=J-1

        IERR=0
        DO J=1, IPHY
          I=INDEX(C1FPPHY,CLPHY(J))
          IF (I.EQ.0) THEN
            WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN FIELD '',A16)') CLPHY(J)
            WRITE(NULERR,*) CLNOTE
            IERR=IERR+1
          ENDIF
        ENDDO
        DO J=1, ICFU
          I=INDEX(C1FPCFU,CLCFU(J))
          IF (I.EQ.0) THEN
            WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN FIELD '',A16)') CLCFU(J)
            WRITE(NULERR,*) CLNOTE
            IERR=IERR+1
          ENDIF
        ENDDO
        DO J=1, IXFU
          I=INDEX(C1FPXFU,CLXFU(J))
          IF (I.EQ.0) THEN
            WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN FIELD '',A16)') CLXFU(J)
            WRITE(NULERR,*) CLNOTE
            IERR=IERR+1
          ENDIF
        ENDDO
        IF (IERR.GT.0) CALL ABOR1('SUFPPHY: ABOR1 CALLED')


!        Post-processing on physics :
        KPHYFPB=IPHY
        DO JFLD=1,KPHYFPB
          KCPHYFP(JFLD)=((INDEX(C1NAMP,CLPHY(JFLD))-1)/16)+1
        ENDDO
        IF (IPHY.GT.0) THEN
          IDIM=JPOSPHY
          CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLDPHY,IDIM,IPHY,
     &     KAPHYFP,KIPHYFP)
        ENDIF

!        Post-processing on cumulated fluxes :
        KCFUFPB=ICFU
        DO JFLD=1,KCFUFPB
          KCCFUFP(JFLD)=((INDEX(C1NAMC,CLCFU(JFLD))-1)/16)+1
        ENDDO
        IF (ICFU.GT.0) THEN
          IDIM=JPOSCFU
          CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLDCFU,IDIM,ICFU,
     &     KACFUFP,KICFUFP)
        ENDIF

!        Post-processing on instantaneous fluxes :
        KXFUFPB=IXFU
        DO JFLD=1,KXFUFPB
          KCXFUFP(JFLD)=((INDEX(C1NAMX,CLXFU(JFLD))-1)/16)+1
        ENDDO
        IF (IXFU.GT.0) THEN
          IDIM=JPOSXFU
          CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLDXFU,IDIM,IXFU,
     &     KAXFUFP,KIXFUFP)
        ENDIF

      ENDIF


      RETURN
      END SUBROUTINE SUFPPHY
