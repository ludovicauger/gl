SUBROUTINE CHGRIDF(CDFN,LDLIMDRYQ,KIO1,KIO2,KOUT &
                  &,KGP,KFIRST,KLAST,PB1,PB2,KLENBUF,KSTABUF &
                  &,LDIO1,LDIO2,KPCKFGP,KEXPBGP)

!**** *CHGRIDF*  - Add or subtract grid-point fields.

!     Purpose.
!     --------
!        To add or subtract two buffer/workfiles.

!**   Interface.
!     ----------
!        *CALL* *CHGRIDF

!        Explicit arguments :      
!        --------------------

!             CDFN    : 'SUB' or 'ADD'
!             LDLIMDRYQ : .TRUE. if humidity increment is to be limited
!             KIO1    : workfile number 1
!             KIO2    : workfile number 2
!             KOUT    : workfile to write to (=1 or 2)
!             KGP     : number of fields
!             KFIRST  : number of first field to add/sub
!             KLAST   : number of last field to add/sub
!             PB1     : Buffer 1
!             PB2     : Buffer 2
!             KLENBUF : Buffer length
!             KSTABUF : start adresses in Buffer 
!             LDIO1   : .TRUE. if real IO on input 1
!             LDIO2   : .TRUE. if real IO on input 2
!             KPCKFGP : packing factor for IO
!             KEXPBGP : number of bits for exponent in packed data

!        Implicit arguments :      
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        E. Andersson *ECMWF*
!        Based on CPGRIDF by R. El Khatib

!     Modifications.
!     --------------
!        Original   : 96-04-25
!        L. Isaksen : 96-05-05  Adapted for Message Passing
!        A. Simmons : 96-11-25  No increment for low humidity values
!        E. Holm    : 98-06-28  Included ozone
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal code under LRPOLE.
!        E. Holm    : 99-05-03  Prevent increments causing negative ozone
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NPROMA   ,NFLEVG
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,NSLBR
USE YOMGEM   , ONLY : NGPTOT


IMPLICIT NONE


INTEGER_M,       INTENT(IN)  :: KIO1,KIO2,KOUT,KLENBUF
INTEGER_M,       INTENT(IN)  :: KGP,KFIRST,KLAST
INTEGER_M,       INTENT(IN)  :: KSTABUF(NDGSA:NSLBR)
INTEGER_M,       INTENT(IN)  :: KPCKFGP,KEXPBGP
REAL_B,          INTENT(INOUT)  :: PB1(KLENBUF)
REAL_B,          INTENT(INOUT)  :: PB2(KLENBUF)
LOGICAL,       INTENT(IN)  :: LDIO1,LDIO2,LDLIMDRYQ
CHARACTER*3,   INTENT(IN)  :: CDFN
REAL_B :: ZGP1(NPROMA,KGP),ZGP2(NPROMA,KGP),ZGPOUT(NPROMA,KGP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBL, IBUFLEN, IEND, IENDROW, IMAXRECS, INUMB,&
             &IPCT, IST, ISTROW, IZBUFF, J, JGP, JKGLO, &
             &JLAT


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (LMESSP) THEN

!*       1.    PREAMBLE (MESSAGE PASSING VERSION)
!              ----------------------------------

  IPCT=1

!*       2.   ADD/SUB GRID-POINT DATA

  DMPACKETS_LOOP: DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    IST =1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(NPROMA,IPCT,KGP,KIO1,NDGSA,PB1,KLENBUF,&
     &KSTABUF(IPCT),JKGLO,LDIO1,IST,IEND,&
     &KPCKFGP,KEXPBGP,ZGP1)
    CALL SC2RDG(NPROMA,IPCT,KGP,KIO2,NDGSA,PB2,KLENBUF,&
     &KSTABUF(IPCT),JKGLO,LDIO2,IST,IEND,&
     &KPCKFGP,KEXPBGP,ZGP2)

    DO JGP=1,KGP

!*          Fields which are not touched

      IF(JGP < KFIRST .OR. JGP > KLAST) THEN
        DO J=IST,IEND
          ZGPOUT(J,JGP)=ZGP1(J,JGP)
        ENDDO

!*          Humidity

      ELSEIF(JGP >= KFIRST .AND. JGP <= (KFIRST+NFLEVG)) THEN
        IF(CDFN == 'ADD') THEN
          DO J=IST,IEND
            IF((ZGP1(J,JGP) <= -_ONE_).AND.LDLIMDRYQ)THEN
              ZGPOUT(J,JGP)=-1.E-6_JPRB*(_ONE_+ZGP1(J,JGP))
            ELSE
              ZGPOUT(J,JGP)=ZGP1(J,JGP)+ZGP2(J,JGP)
            ENDIF
          ENDDO
        ELSEIF(CDFN == 'SUB') THEN
          DO J=IST,IEND
            IF((ZGP1(J,JGP) < 5.E-6_JPRB).AND.LDLIMDRYQ)THEN
              ZGPOUT(J,JGP)=MIN(-_ONE_,-_ONE_-1.E6_JPRB*ZGP1(J,JGP))
            ELSE
              ZGPOUT(J,JGP)=ZGP1(J,JGP)-ZGP2(J,JGP)
            ENDIF
          ENDDO
        ENDIF

!*          Ozone (assumed to come directly after humidity)

      ELSEIF(JGP >= (KFIRST+NFLEVG+1) .AND. JGP <= KLAST) THEN
        IF(CDFN == 'ADD') THEN
          DO J=IST,IEND
            ZGPOUT(J,JGP)=MAX(1.E-9_JPRB,ZGP1(J,JGP)+ZGP2(J,JGP))
          ENDDO
        ELSEIF(CDFN == 'SUB') THEN
          DO J=IST,IEND
            ZGPOUT(J,JGP)=ZGP1(J,JGP)-ZGP2(J,JGP)
          ENDDO
        ENDIF
      ENDIF
    ENDDO

    IF(KOUT == 1) THEN
      CALL SC2WRG(NPROMA,IPCT,KGP,KIO1,NDGSA,PB1,KLENBUF,&
       &KSTABUF(IPCT),JKGLO,LDIO1,IST,IEND,&
       &KPCKFGP,KEXPBGP,ZGPOUT)
    ELSEIF(KOUT == 2) THEN
      CALL SC2WRG(NPROMA,IPCT,KGP,KIO2,NDGSA,PB2,KLENBUF,&
       &KSTABUF(IPCT),JKGLO,LDIO2,IST,IEND,&
       &KPCKFGP,KEXPBGP,ZGPOUT)
    ENDIF

  ENDDO DMPACKETS_LOOP

ELSE

!*       1.    PREAMBLE (SHARED MEMORY VERSION)
!              --------------------------------

  INUMB=1
  IZBUFF=0
  IBUFLEN=0
  IF (LDIO1) THEN
    CALL MIOBUFR(KIO1,INUMB,IZBUFF,IZBUFF,IBUFLEN)
    CALL MIOSREC(KIO1,-1,0,IMAXRECS,0,0)
  ENDIF
  IF(LDIO2) THEN
    CALL MIOBUFR(KIO2,INUMB,IZBUFF,IZBUFF,IBUFLEN)
    CALL MIOSREC(KIO2,-1,0,IMAXRECS,0,0)
  ENDIF


!*       2.   ADD/SUB GRID-POINT DATA

  SMPACKETS_LOOP: DO JLAT=NDGSA,NSLBR

    IF(NSLBCT(3,JLAT) == 1) THEN
      ISTROW=MAX(1,NSLBCT(1,JLAT))
      IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
      IPCT = NLATPBF(ISTROW)
      IST  = NCIST(ISTROW)
      IEND = NCIEND(IENDROW)
      CALL SC2RDG(NPROMA,IPCT,KGP,KIO1,NDGSA,PB1,KLENBUF,&
       &KSTABUF(IPCT),1,LDIO1,IST,IEND,KPCKFGP,&
       &KEXPBGP,ZGP1)
      CALL SC2RDG(NPROMA,IPCT,KGP,KIO2,NDGSA,PB2,KLENBUF,&
       &KSTABUF(IPCT),1,LDIO2,IST,IEND,KPCKFGP,&
       &KEXPBGP,ZGP2)

      DO JGP=1,KGP

!*            Fields which are not touched

        IF(JGP < KFIRST .OR. JGP > KLAST) THEN
          DO J=IST,IEND
            ZGPOUT(J,JGP)=ZGP1(J,JGP)
          ENDDO

!*            Humidity

        ELSEIF(JGP >= KFIRST .AND. JGP <= (KFIRST+NFLEVG)) THEN
          IF(CDFN == 'ADD') THEN
            DO J=IST,IEND
              IF((ZGP1(J,JGP) <= -_ONE_).AND.LDLIMDRYQ)THEN
                ZGPOUT(J,JGP)=-1.E-6_JPRB*(_ONE_+ZGP1(J,JGP))
              ELSE
                ZGPOUT(J,JGP)=ZGP1(J,JGP)+ZGP2(J,JGP)
              ENDIF
            ENDDO
          ELSEIF(CDFN == 'SUB') THEN
            DO J=IST,IEND
              IF((ZGP1(J,JGP) < 5.E-6_JPRB).AND.LDLIMDRYQ)THEN
                ZGPOUT(J,JGP)=MIN(-_ONE_,-_ONE_-1.E6_JPRB*ZGP1(J,JGP))
              ELSE
                ZGPOUT(J,JGP)=ZGP1(J,JGP)-ZGP2(J,JGP)
              ENDIF
            ENDDO
          ENDIF

!*            Ozone (assumed to come directly after humidity)

        ELSEIF(JGP >= (KFIRST+NFLEVG+1) .AND. JGP <= KLAST) THEN
          IF(CDFN == 'ADD') THEN
            DO J=IST,IEND
              ZGPOUT(J,JGP)=MAX(1.E-9_JPRB,ZGP1(J,JGP)+ZGP2(J,JGP))
            ENDDO
          ELSEIF(CDFN == 'SUB') THEN
            DO J=IST,IEND
              ZGPOUT(J,JGP)=ZGP1(J,JGP)-ZGP2(J,JGP)
            ENDDO
          ENDIF
        ENDIF
      ENDDO

      IF(KOUT == 1) THEN
        CALL SC2WRG(NPROMA,IPCT,KGP,KIO1,NDGSA,PB1,KLENBUF,&
         &KSTABUF(IPCT),1,LDIO1,IST,IEND,KPCKFGP,KEXPBGP,&
         &ZGPOUT)
      ELSEIF(KOUT == 2) THEN
        CALL SC2WRG(NPROMA,IPCT,KGP,KIO2,NDGSA,PB2,KLENBUF,&
         &KSTABUF(IPCT),1,LDIO2,IST,IEND,KPCKFGP,KEXPBGP,&
         &ZGPOUT)
      ENDIF
    ENDIF

  ENDDO SMPACKETS_LOOP

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CHGRIDF
