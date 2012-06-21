      SUBROUTINE WVRG2XF(PBETARG,KLEN)


      USE PTRGP0   , ONLY : MWAVES0
      USE PTRGP9   , ONLY : MWAVES9
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NPROMA
      USE YOMDPHY  , ONLY : NGP
      USE YOMCT0   , ONLY : LIOGPP   ,LMESSP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NBDYSZ
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB

#ifdef DOC

!**** *WVRG2XF*  - stores charnock parameter into work array 

!     Purpose.
!     --------
!                 stores charnock parameter into work array

!**   Interface.
!     ----------
!        *CALL* *WVRG2XF(....*

!        Explicit arguments : 
!        ------------------
!               KFILE   - indicator for which file is to be read
!                         KFILE = 0 the CFNISH file is read
!                         KFILE = 1 the CFNGSH file is read
!                         KFILE = 2 the CFNRF  file is read
!                         KFILE = 5 the CFNPL file is read
!               KGP     - dimension for PFIELD
!               LDINOR  - switch for initializing the orography
!               LDSPOR  - switch indicating whether spectral orography
!                         field has been read
!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------


!     Author.
!     -------
!        LARS ISAKSEN *ECMWF*
!        JIM DOYLE
!        Modified 97-06-13 by J. Bidlot : use of the wave specific parts
!                                         of the work array.

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
      END INTERFACE

      REAL PBETARG(KLEN)
      REAL ZFLOCAL(NBDYSZ)
      REAL ZGP(NPROMA,NGP)


!     write(nulout,*) ' PBETARG ',PBETARG
      IF(LMESSP )THEN

        CALL IDISGPF(PBETARG,ZFLOCAL)
      ELSE
!*         COPY TO LON-LAT FORMAT
        IND=0
        DO JGL=1,NDGL
          DO JL=1,NLOEN(JGL)
            ZFLOCAL(JL+NSTAGP(JGL))=PBETARG(IND+JL)
          ENDDO
          IND=IND+NLOEN(JGL)
        ENDDO
        DO JGL=1,NDGL
          ZFLOCAL(0+NSTAGP(JGL)) = ZFLOCAL(NLOEN(JGL)+NSTAGP(JGL))
          ZFLOCAL(NLOEN(JGL)+1+NSTAGP(JGL)) = ZFLOCAL(1+NSTAGP(JGL))
          ZFLOCAL(NLOEN(JGL)+2+NSTAGP(JGL)) = ZFLOCAL(2+NSTAGP(JGL))
        ENDDO
      ENDIF

      ICHFLD = MWAVES0 
      ICHFLD9 = MWAVES9 

      IF(LMESSP )THEN
!*       READ WORK FILE
        DO JSTGLO=1,NGPTOT,NPROMA
          IST    = 1
          IEND   = MIN(NPROMA,NGPTOT-JSTGLO+1)
          IPCT   = 1

          CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &      GPPBUF,NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-1)*NGP,LIOGPP,
     &      IST,IEND,NPCKFGP,NEXPBGP,ZGP)

!*       COPY DATA INTO WORKFILE
          DO JROF =IST,IEND
            ZGP(JROF,ICHFLD) = ZFLOCAL(JSTGLO+JROF-1)
            ZGP(JROF,ICHFLD9) = ZFLOCAL(JSTGLO+JROF-1)
          ENDDO
          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &     GPPBUF,NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-1)*NGP,LIOGPP,
     &     IST,IEND,NPCKFGP,NEXPBGP,ZGP)
        ENDDO

      ELSE

!*       READ WORK FILE
        DO JJPCT=NDGSA,NSLBR
          IF (NSLBCT(3,JJPCT) .EQ. 1) THEN
            ISTROW  = MAX(1,NSLBCT(1,JJPCT))
            IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))

            IST    = NCIST(ISTROW)
            IEND   = NCIEND(IENDROW)
            IPCT   = JJPCT

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &        GPPBUF,NLENGPPB,NSTAGPPB(IPCT),LIOGPP,
     &        IST,IEND,NPCKFGP,NEXPBGP,ZGP)

!*       COPY DATA INTO WORKFILE
            IOFFS=NSTAGP(ISTROW)-1
            DO JROF = IST,IEND
              ZGP(JROF,ICHFLD) = ZFLOCAL(IOFFS+JROF)
              ZGP(JROF,ICHFLD9) = ZFLOCAL(IOFFS+JROF)
            ENDDO

            CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),LIOGPP,
     &       IST,IEND,NPCKFGP,NEXPBGP,ZGP)
          ENDIF
        ENDDO
      ENDIF
      WRITE(NULOUT,*) ' In WVRG2XF : Grid point norm for Charnock '
      CALL GPNORM2(1,ICHFLD,NGP,NIOGPP,
     &   GPPBUF,NLENGPPB,NSTAGPPB,LIOGPP,
     &   NPCKFGP,NEXPBGP)
!     CALL ABOR1('WVRG2XF : STOP ')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WVRG2XF
