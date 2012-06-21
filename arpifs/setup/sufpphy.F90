SUBROUTINE SUFPPHY(KPHYFPB,KCPHYFP,KAPHYFP,KIPHYFP,&
                   &KCFUFPB,KCCFUFP,KACFUFP,KICFUFP,&
                   &KXFUFPB,KCXFUFP,KAXFUFP,KIXFUFP,&
                   &LDNOFIL,CDYFILE)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULNAM   ,NULOUT
USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSPHY  ,JPOSCFU  ,JPOSXFU
USE YOMAFN   , ONLY : C1NAMP   ,C1NAMC   ,C1NAMX
USE YOMFPC   , ONLY : CFPDOM   ,CFPPHY   ,CFPCFU   ,CFPXFU   ,&
            &C1FPPHY  ,C1FPCFU  ,C1FPXFU  ,NFPDOM   ,NFPPHY   ,&
            &NFPCFU   ,NFPXFU

#ifdef DOC

!**** *SUFPPHY*  - INITIALIZE REQUESTS ON PHYSICS

!     PURPOSE.
!     --------
!        INITIALIZE PHYSIC REQUESTS OF POST-PROCESSING AT A GIVEN TIME STEP.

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
!        Modified : 99-05-06 D.Dent   : more flexible PP options
!        Modified : 00-05-25 R. El Khatib : abort if unknown fields
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCFUFPB
INTEGER_M :: KPHYFPB
INTEGER_M :: KXFUFPB

!     DUMMY LOGICAL SCALARS
LOGICAL LDNOFIL



INTEGER_M :: KCPHYFP(NFPPHY),KCCFUFP(NFPCFU),KCXFUFP(NFPXFU)
INTEGER_M :: KAPHYFP(NFPPHY),KACFUFP(NFPCFU),KAXFUFP(NFPXFU)
INTEGER_M :: KIPHYFP(NFPDOM,NFPPHY),&
        &KICFUFP(NFPDOM,NFPCFU),KIXFUFP(NFPDOM,NFPXFU)
CHARACTER*120 CDYFILE

CHARACTER*16 CLPHY(JPOSPHY), CLCFU(JPOSCFU), CLXFU(JPOSXFU)
CHARACTER*((JPOSDOM*(JPOSLEN+1))-1)&
            &CLDPHY(JPOSPHY), CLDCFU(JPOSCFU), CLDXFU(JPOSXFU)
CHARACTER*50 CLNOTE

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, ICFU, IDIM, IERR, IPHY, IXD, IXFU, J, JDOM, JFLD

#include "namfpphy.h"

IXD=JPOSDOM
IERR=0

!        Post-processing on physics :
KPHYFPB=NFPPHY
DO JFLD=1,KPHYFPB
  I=INDEX(C1NAMP,CFPPHY(JFLD))
  IF (I > 0) THEN
    KCPHYFP(JFLD)=((I-1)/16)+1
    KAPHYFP(JFLD)=NFPDOM
  ELSE
    WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN REQUESTED FIELD '',A16)') CFPPHY(JFLD)
    WRITE(NULOUT,*) CLNOTE
    IERR=IERR+1
  ENDIF
ENDDO
IF (IERR > 0) CALL ABOR1('SUFPPHY: ABOR1 CALLED')
DO JFLD=1,KPHYFPB
  DO JDOM=1,KAPHYFP(JFLD)
    KIPHYFP(JDOM,JFLD)=JDOM
  ENDDO
ENDDO

!        Post-processing on cumulated fluxes :
KCFUFPB=NFPCFU
DO JFLD=1,KCFUFPB
  I=INDEX(C1NAMC,CFPCFU(JFLD))
  IF (I > 0) THEN
    KCCFUFP(JFLD)=((I-1)/16)+1
    KACFUFP(JFLD)=NFPDOM
  ELSE
    WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN REQUESTED FIELD '',A16)') CFPCFU(JFLD)
    WRITE(NULOUT,*) CLNOTE
    IERR=IERR+1
  ENDIF
ENDDO
IF (IERR > 0) CALL ABOR1('SUFPPHY: ABOR1 CALLED')
DO JFLD=1,KCFUFPB
  DO JDOM=1,KACFUFP(JFLD)
    KICFUFP(JDOM,JFLD)=JDOM
  ENDDO
ENDDO

!        Post-processing on instantaneous fluxes :
KXFUFPB=NFPXFU
DO JFLD=1,KXFUFPB
  I=INDEX(C1NAMX,CFPXFU(JFLD))
  IF (I > 0) THEN
    KCXFUFP(JFLD)=((I-1)/16)+1
    KAXFUFP(JFLD)=NFPDOM
  ELSE
    WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN REQUESTED FIELD '',A16)') CFPXFU(JFLD)
    WRITE(NULOUT,*) CLNOTE
    IERR=IERR+1
  ENDIF
ENDDO
IF (IERR > 0) CALL ABOR1('SUFPPHY: ABOR1 CALLED')
DO JFLD=1,KXFUFPB
  DO JDOM=1,KAXFUFP(JFLD)
    KIXFUFP(JDOM,JFLD)=JDOM
  ENDDO
ENDDO

IF (.NOT.LDNOFIL) THEN

!*       2. INITIALIZE REQUESTS IF POST-PROCESSING CONTROL FILE
!           ---------------------------------------------------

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
    IF (CLPHY(J) == ' ') GO TO 306
  ENDDO
  306 CONTINUE
  IPHY=J-1
  DO J=1, JPOSCFU
    IF (CLCFU(J) == ' ') GO TO 307
  ENDDO
  307 CONTINUE
  ICFU=J-1
  DO J=1, JPOSXFU
    IF (CLXFU(J) == ' ') GO TO 308
  ENDDO
  308 CONTINUE
  IXFU=J-1

  IERR=0
  DO J=1, IPHY
    I=INDEX(C1FPPHY,CLPHY(J))
    IF (I == 0) THEN
      WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN SELECTED FIELD '',A16)') CLPHY(J)
      WRITE(NULOUT,*) CLNOTE
      IERR=IERR+1
    ENDIF
  ENDDO
  DO J=1, ICFU
    I=INDEX(C1FPCFU,CLCFU(J))
    IF (I == 0) THEN
      WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN SELECTED FIELD '',A16)') CLCFU(J)
      WRITE(NULOUT,*) CLNOTE
      IERR=IERR+1
    ENDIF
  ENDDO
  DO J=1, IXFU
    I=INDEX(C1FPXFU,CLXFU(J))
    IF (I == 0) THEN
      WRITE(UNIT=CLNOTE,FMT='('' UNKNOWN SELECTED FIELD '',A16)') CLXFU(J)
      WRITE(NULOUT,*) CLNOTE
      IERR=IERR+1
    ENDIF
  ENDDO
  IF (IERR > 0) CALL ABOR1('SUFPPHY: ABOR1 CALLED')


!        Post-processing on physics :
  KPHYFPB=MAX(IPHY,KPHYFPB)
  DO JFLD=1,IPHY
    KCPHYFP(JFLD)=((INDEX(C1NAMP,CLPHY(JFLD))-1)/16)+1
  ENDDO
  IF (IPHY > 0) THEN
    IDIM=JPOSPHY
    CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLDPHY,IDIM,IPHY,KAPHYFP,KIPHYFP)
  ENDIF

!        Post-processing on cumulated fluxes :
  KCFUFPB=MAX(ICFU,KCFUFPB)
  DO JFLD=1,ICFU
    KCCFUFP(JFLD)=((INDEX(C1NAMC,CLCFU(JFLD))-1)/16)+1
  ENDDO
  IF (ICFU > 0) THEN
    IDIM=JPOSCFU
    CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLDCFU,IDIM,ICFU,KACFUFP,KICFUFP)
  ENDIF

!        Post-processing on instantaneous fluxes :
  KXFUFPB=MAX(IXFU,KXFUFPB)
  DO JFLD=1,IXFU
    KCXFUFP(JFLD)=((INDEX(C1NAMX,CLXFU(JFLD))-1)/16)+1
  ENDDO
  IF (IXFU > 0) THEN
    IDIM=JPOSXFU
    CALL SUFPDOM(CFPDOM,IXD,NFPDOM,CLDXFU,IDIM,IXFU,KAXFUFP,KIXFUFP)
  ENDIF

ENDIF


RETURN
END SUBROUTINE SUFPPHY
