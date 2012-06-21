      SUBROUTINE SUTOPH(KULOUT)

!**** *SUTOPH*   - Initialize common YOMTOPH top parameterization

!     Purpose.
!     --------
!           Initialize YOMTOPH, the common that contains the top pressure
!           and the first level of parameterization
!           it also contains mesospheric drag vertical profil

!**   Interface.
!     ----------
!        *CALL* *SUTOPH(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMTOPH, YOMSTA

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE

!     Author.
!     -------
!        A. Lasserre-Bigorry

!     Modifications.
!     --------------
!        Original : 91-06-10
!        Modified 92-02-22 by M. Deque (test of consistency between phys. para.)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified 93-11-17 by Ph. Dandin : FMR scheme with MF physics
!        Modified 97-05-17 by M. Deque   : frozen FMR                 
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMLUN   , ONLY : NULNAM
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMSTA   , ONLY : STPRE
      USE YOMTOPH  , ONLY : RMESOU   ,RMESOT   ,NTQSAT   ,NTDIFU   ,
     &            NTCOEF   ,NTDRAG   ,NTCVIM   ,NTPLUI   ,NTRADI   ,
     &            NTNEBU   ,NTOZON   ,NTDRME   ,ETQSAT   ,ETDIFU   ,
     &            ETCOEF   ,ETDRAG   ,ETCVIM   ,ETPLUI   ,ETRADI   ,
     &            ETNEBU   ,ETOZON   ,ETDRME   ,XDRMUK   ,XDRMUP   ,
     &            XDRMTK   ,XDRMTP
      USE YOMPHY   , ONLY : LRAY     ,LRAYFM   ,LRAYFM15 ,LRRMES
      USE YOEPHY   , ONLY : LAGPHY

      IMPLICIT LOGICAL(L)
#include "namtoph.h"

!*    Mesospheric drag shape function

!     PMESUF(PAP,PAPX) = MAX( (PAPX-PAP)/MAX(PAP**1.5,1.E-10),0. )
      PMESUF(PAP,PAPX) = MAX( (PAPX-PAP)/MAX(PAP,1.E-10),0. )
      PMESTF(PAP,PAPX) = MAX( (PAPX-PAP)/MAX(PAP,1.E-10),0. )

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------


!        1.1 Set implicit default values

      ETQSAT=0.
      ETDIFU=0.
      ETCOEF=0.
      ETDRAG=0.
      ETCVIM=0.
      ETPLUI=0.
      ETRADI=0.
      ETNEBU=0.
      ETOZON=0.
      ETDRME=0.
      NTQSAT=1
      NTDIFU=1
      NTCOEF=1
      NTDRAG=1
      NTCVIM=1
      NTPLUI=1
      NTRADI=1
      NTNEBU=1
      NTOZON=1
      NTDRME=1

      XDRMUK=0.
      XDRMUP=0.
      XDRMTK=0.
      XDRMTP=0.

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF


!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

      CALL POSNAM(NULNAM,'NAMTOPH')
      READ(NULNAM,NAMTOPH)

!*       2.1  Search corresponding level, to pressure in NAMTOPH
!             for each parameterization

      IF(ETQSAT.NE.0.) CALL SEAPRE (ETQSAT,NTQSAT,STPRE,NFLEVG)
      IF(ETDIFU.NE.0.) CALL SEAPRE (ETDIFU,NTDIFU,STPRE,NFLEVG)
      IF(ETCOEF.NE.0.) CALL SEAPRE (ETCOEF,NTCOEF,STPRE,NFLEVG)
      IF(ETDRAG.NE.0.) CALL SEAPRE (ETDRAG,NTDRAG,STPRE,NFLEVG)
      IF(ETCVIM.NE.0.) CALL SEAPRE (ETCVIM,NTCVIM,STPRE,NFLEVG)
      IF(ETPLUI.NE.0.) CALL SEAPRE (ETPLUI,NTPLUI,STPRE,NFLEVG)
      IF(ETRADI.NE.0.) THEN
        IF (LRAY) THEN
          CALL SEAPRE (ETRADI,NTRADI,STPRE,NFLEVG)
        ENDIF
        IF (LRAYFM.OR.LRAYFM15) THEN
          ETRADI=0.
          NTRADI=1
        ENDIF
      ENDIF
      IF(ETNEBU.NE.0.) CALL SEAPRE (ETNEBU,NTNEBU,STPRE,NFLEVG)
      IF(ETOZON.NE.0.) CALL SEAPRE (ETOZON,NTOZON,STPRE,NFLEVG)
      IF(ETDRME.NE.0.) CALL SEAPRE (ETDRME,NTDRME,STPRE,NFLEVG)
!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMTOPH '')')
      WRITE(UNIT=KULOUT,FMT='('' ETQSAT = '',E10.4,'' NTQSAT = '',I10
     &     ,'' ETDIFU = '',E10.4,'' NTDIFU = '',I10
     &   ,/,'' ETCOEF = '',E10.4,'' NTCOEF = '',I10
     &     ,'' ETDRAG = '',E10.4,'' NTDRAG = '',I10
     &   ,/,'' ETCVIM = '',E10.4,'' NTCVIM = '',I10
     &     ,'' ETPLUI = '',E10.4,'' NTPLUI = '',I10
     &   ,/,'' ETRADI = '',E10.4,'' NTRADI = '',I10
     &     ,'' ETNEBU = '',E10.4,'' NTNEBU = '',I10
     &   ,/,'' ETOZON = '',E10.4,'' NTOZON = '',I10
     &     ,'' ETDRME = '',E10.4,'' NTDRME = '',I10
     &   ,/,'' XDRMUK = '',E10.4,'' XDRMUP = '',E10.4
     &     ,'' XDRMTK = '',E10.4,'' XDRMTP = '',E10.4
     &     )')
     &    ETQSAT,NTQSAT,ETDIFU,NTDIFU
     &   ,ETCOEF,NTCOEF,ETDRAG,NTDRAG
     &   ,ETCVIM,NTCVIM,ETPLUI,NTPLUI
     &   ,ETRADI,NTRADI,ETNEBU,NTNEBU
     &   ,ETOZON,NTOZON,ETDRME,NTDRME
     &   ,XDRMUK,XDRMUP,XDRMTK,XDRMTP

!     VERIFICATION OF CONSISTENCY BETWEEN PHYSICAL PARAMETERIZATION

      IF (ETCOEF.GT.ETDIFU.OR.ETCOEF.GT.ETDRAG)THEN
        WRITE(UNIT=KULOUT,FMT='('' ETCOEF TOO LOW '')')
        CALL ABOR1('SUTOPH')
      ENDIF
      IF (ETQSAT.GT.ETNEBU.OR.ETQSAT.GT.ETPLUI.OR.ETQSAT.GT.ETCVIM)THEN
        WRITE(UNIT=KULOUT,FMT='('' ETQSAT TOO LOW '')')
        CALL ABOR1('SUTOPH')
      ENDIF
      IF (ETCVIM.GT.ETNEBU)THEN
        WRITE(UNIT=KULOUT,FMT='('' ETCVIM TOO LOW '')')
        CALL ABOR1('SUTOPH')
      ENDIF

!*       4.    INITIALIZE MESOSPHERIC DRAG FOR U,V AND T
!              -----------------------------------------

      IF (LRRMES.AND..NOT.LAGPHY) THEN
        WRITE (UNIT=KULOUT,FMT='('' PROFIL VERTICAL DE DRAG MESO'',/
     &   ,'' LEV'',T15,''VITESSE'',T45,''TEMPERATURE'')')
        DO JLEV=1,NFLEVG
          RMESOU(JLEV)=XDRMUK*PMESUF(STPRE(JLEV),XDRMUP)
          RMESOT(JLEV)=XDRMTK*PMESTF(STPRE(JLEV),XDRMTP)
          ZMESU=1./MAX(1.E-8,RMESOU(JLEV)*3600.*24.)
          ZMEST=1./MAX(1.E-8,RMESOT(JLEV)*3600.*24.)
          WRITE (UNIT=KULOUT,FMT='(I3,T10,E9.3,T20,G9.3,T40,E9.3,T50
     &     ,G9.3)') JLEV,RMESOU(JLEV),ZMESU,RMESOT(JLEV),ZMEST
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUTOPH
