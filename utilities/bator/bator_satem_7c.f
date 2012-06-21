      SUBROUTINE BATOR_SATEM_7C(ROLL,MOBS,KDIMO,KADRO,KNBOBS,
     S                          KNBST,KPRST)
!-----------------------------------------------------------------------
!  Transformation d'un SATEM 14+3 couches en un SATEM 7+3 couches
!-----------------------------------------------------------------------

!  - 0 -  Declaration et initialisations des variables
!         --------------------------------------------


#include "pardimo_bator.h"
#include "yomddrp_bator.h"
#include "yomlwp_bator.h"
#include "yompin_bator.h"
#include "yomtomv_bator.h"
#include "yomcsts_bator.h"
#include "yomctpm_bator.h"

C------------------------------------------------------------------------

      INTEGER   MOBS(KDIMO),KADRO(KNBOBS)
      REAL      ROLL(KDIMO)

      INTEGER   IOCQCV(JPONCZ),IOCQPA(JPONCZ)
      INTEGER   INCQCV(JPNNCZ),INCQPA(JPNNCZ),IOWAG(20)
      REAL      ZPBASZ(JPNNCZ),ZPHAUTZ(JPNNCZ)
      REAL      ZODZ(JPONCZ),ZNDZ(JPNNCZ),ZNPBAS(JPNNCZ)


#include "yombitu_bator.h"

      ZPBASZ( 1) = 100000.
      ZPBASZ( 2) =  70000.
      ZPBASZ( 3) =  50000.
      ZPBASZ( 4) =  30000.
      ZPBASZ( 5) =  10000.
      ZPBASZ( 6) =   5000.
      ZPBASZ( 7) =   3000.

      ZPHAUTZ(1) =  70000.
      ZPHAUTZ(2) =  50000.
      ZPHAUTZ(3) =  30000.
      ZPHAUTZ(4) =  10000.
      ZPHAUTZ(5) =   5000.
      ZPHAUTZ(6) =   3000.
      ZPHAUTZ(7) =   1000.

      ICQUN      =      1

!-----------------------------------------------------------------------

!  - 1 -  Boucle sur les messages de la categorie NSATEM
!         ----------------------------------------------

      DO JSTM=1,KNBST
        IOWAG  = 0
        ZODZ   = RABSI
        ZNDZ   = RABSI
        IOCQCV = 0
        IOCQPA = 0

        ZNPBAS(:) = ZPBASZ(:)

        IADO = KADRO(KPRST+JSTM)
        ITPM = MOD( MOBS(IADO+NCIOCH) , 1000 )
        IF ( ITPM.NE.NSTMCD ) CYCLE
        INLV = MOBS(IADO+NCINLV)
        DO JW=1,INLV
          IADW = IADO + NCILET + (JW-1)*NCILBO
          IVNM = MOBS(IADW+NCIVNM)
          IF ( IVNM.EQ.NVNUMB(67) ) THEN
            MOBS(IADW+NCIVNM) = NVNUMB(4)
            ROLL(IADW+NCIVAR) = RCOEF*RG*ROLL(IADW+NCIVAR)*
     &         ALOG10(ROLL(IADW+NCIPRL)/ROLL(IADW+NCIPPP))
          ENDIF
        ENDDO

!-----------------------------------------------------------------------

!  - 2 -  Selection des wagons
!         --------------------

        IGOR  = 0
        IPREF = 0

        DO JW=1,INLV
          IADW   = IADO + NCILET + (JW-1)*NCILBO
          IVNM   = MOBS(IADW+NCIVNM)
          ZPPP   = ROLL(IADW+NCIPPP)
          ZPRL   = ROLL(IADW+NCIPRL)
          ZVAR   = ROLL(IADW+NCIVAR)
          IFLG   = MOBS(IADW+NCIFLG)
          INDICE = 0

          IF ( IVNM.EQ.NVNUMB(4) ) THEN

            IF ( ZPPP.EQ.85000. ) THEN
              INDICE = 1
              IF ( ZPRL.NE.ZPBASZ(1) ) ZNPBAS(1) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.70000. ) THEN
              INDICE = 2
              IF ( ZPRL.NE.ZPBASZ(1) .AND. IPREF.EQ.0 )
     &           ZNPBAS(1) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.50000. ) THEN
              INDICE = 3
              IF ( ZPRL.NE.ZPBASZ(2) .AND. IPREF.EQ.0 )
     &           ZNPBAS(2) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.40000. ) THEN
              INDICE = 4
              IF ( ZPRL.NE.ZPBASZ(3) .AND. IPREF.EQ.0 )
     &           ZNPBAS(3) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.30000. ) THEN
              INDICE = 5
              IF ( ZPRL.NE.ZPBASZ(3) .AND. IPREF.EQ.0 )
     &           ZNPBAS(3) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.25000. ) THEN
              INDICE = 6
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     &           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.20000. ) THEN
              INDICE = 7
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     &           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.15000. ) THEN
              INDICE = 8
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     &           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.10000. ) THEN
              INDICE = 9
              IF ( ZPRL.NE.ZPBASZ(4) .AND. IPREF.EQ.0 )
     &           ZNPBAS(4) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.7000. ) THEN
              INDICE = 10
              IF ( ZPRL.NE.ZPBASZ(5).AND.IPREF.EQ.0 )
     &           ZNPBAS(5) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.5000. ) THEN
              INDICE = 11
              IF ( ZPRL.NE.ZPBASZ(5).AND.IPREF.EQ.0 )
     &           ZNPBAS(5) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.3000. ) THEN
              INDICE = 12
              IF ( ZPRL.NE.ZPBASZ(6).AND.IPREF.EQ.0 )
     &           ZNPBAS(6) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.2000. ) THEN
              INDICE = 13
              IF ( ZPRL.NE.ZPBASZ(7).AND.IPREF.EQ.0 )
     &           ZNPBAS(7) = ZPRL
              IPREF  = 1
            ELSE IF ( ZPPP.EQ.1000. ) THEN
              INDICE = 14
            ELSE
              IGOR        = IGOR + 1
              IOWAG(IGOR) = JW
            ENDIF

            IF ( INDICE.GE.1 .AND. INDICE.LE.14 ) THEN
              ZODZ(INDICE)   = ZVAR
              IF ( IFLG.NE.NABSI ) THEN
                IOCQCV(INDICE) = KBITLU(IFLG,1,2)
                IOCQPA(INDICE) = KBITLU(IFLG,3,2)
              ENDIF
            ENDIF

          ELSE
            IGOR        = IGOR + 1
            IOWAG(IGOR) = JW
          ENDIF

        ENDDO

!-----------------------------------------------------------------------

!  - 3 -  Transformation du profil des epaisseurs
!         ---------------------------------------

        IF ( ZODZ(1).NE.RABSI .AND. ZODZ(2).NE.RABSI ) THEN
          ZNDZ(1) = ZODZ(1) + ZODZ(2)
        ELSE IF ( ZODZ(2).NE.RABSI ) THEN
          ZNDZ(1) = ZODZ(2)
        ENDIF

        IF ( ZODZ(3).NE.RABSI ) ZNDZ(2) = ZODZ(3)

        IF ( ZODZ(4).NE.RABSI .AND. ZODZ(5).NE.RABSI ) THEN
          ZNDZ(3) = ZODZ(4) + ZODZ(5)
        ELSE IF ( ZODZ(5).NE.RABSI ) THEN
          ZNDZ(3) = ZODZ(5)
        ENDIF

        IF ( ZODZ(6).NE.RABSI .AND. ZODZ(7).NE.RABSI .AND.
     &       ZODZ(8).NE.RABSI .AND. ZODZ(9).NE.RABSI       ) THEN
          ZNDZ(4) = ZODZ(6) + ZODZ(7) + ZODZ(8) + ZODZ(9)
        ELSE IF ( ZODZ(7).NE.RABSI .AND. ZODZ(8).NE.RABSI .AND.
     &            ZODZ(9).NE.RABSI                              ) THEN
          ZNDZ(4) = ZODZ(7) + ZODZ(8) + ZODZ(9)
        ELSE IF ( ZODZ(8).NE.RABSI .AND. ZODZ(9).NE.RABSI ) THEN
          ZNDZ(4) = ZODZ(8) + ZODZ(9)
        ELSE IF ( ZODZ(9).NE.RABSI ) THEN
          ZNDZ(4) = ZODZ(9)
        ENDIF

        IF ( ZODZ(10).NE.RABSI .AND. ZODZ(11).NE.RABSI ) THEN
          ZNDZ(5) = ZODZ(10) + ZODZ(11)
        ELSE IF ( ZODZ(11).NE.RABSI  ) THEN
          ZNDZ(5) = ZODZ(11)
        ENDIF

        IF ( ZODZ(12).NE.RABSI ) ZNDZ(6) = ZODZ(12)

        IF ( ZODZ(13).NE.RABSI .AND. ZODZ(14).NE.RABSI ) THEN
          ZNDZ(7) = ZODZ(13) + ZODZ(14)
        ELSE IF ( ZODZ(14).NE.RABSI  ) THEN
          ZNDZ(7) = ZODZ(14)
        ENDIF

!-----------------------------------------------------------------------

!  - 4 -  Modification des codes qualite
!         ------------------------------

        INCQCV(1) = MAX0(IOCQCV(1),IOCQCV(2))
        INCQCV(2) = IOCQCV(3)
        INCQCV(3) = MAX0(IOCQCV(4),IOCQCV(5))
        INCQCV(4) = MAX0(IOCQCV(6),IOCQCV(7),IOCQCV(8),IOCQCV(9))
        INCQCV(5) = MAX0(IOCQCV(10),IOCQCV(11))
        INCQCV(6) = IOCQCV(12)
        INCQCV(7) = MAX0(IOCQCV(13),IOCQCV(14))

        INCQPA(1) = MAX0(IOCQPA(1),IOCQPA(2))
        INCQPA(2) = IOCQPA(3)
        INCQPA(3) = MAX0(IOCQPA(4),IOCQPA(5))
        INCQPA(4) = MAX0(IOCQPA(6),IOCQPA(7),IOCQPA(8),IOCQPA(9))
        INCQPA(5) = MAX0(IOCQPA(10),IOCQPA(11))
        INCQPA(6) = IOCQPA(12)
        INCQPA(7) = MAX0(IOCQPA(13),IOCQPA(14))

!-----------------------------------------------------------------------

!  - 6 -  Ecriture des wagons non concernes par la transformation
!         du profil
!         -------------------------------------------------------

        IADW = IADO + NCILET

        DO JC=1,IGOR
          IOADW = IADO + NCILET + (IOWAG(JC)-1)*NCILBO
          MOBS(IADW+NCIVNM) = MOBS(IOADW+NCIVNM)
          ROLL(IADW+NCIPPP) = ROLL(IOADW+NCIPPP)
          ROLL(IADW+NCIPRL) = ROLL(IOADW+NCIPRL)
          ROLL(IADW+NCIVAR) = ROLL(IOADW+NCIVAR)
          MOBS(IADW+NCIFLG) = MOBS(IOADW+NCIFLG)
          IADW = IADW + NCILBO
        ENDDO

!-----------------------------------------------------------------------

!  - 7 -  Saisie du profil modifie
!         ------------------------

        DO JCZ=1,JPNNCZ
          IF ( ZNDZ(JCZ).NE.RABSI ) THEN
            MOBS(IADW+NCIVNM) = NVNUMB(4)
            ROLL(IADW+NCIPPP) = ZPHAUTZ(JCZ)
            ROLL(IADW+NCIPRL) = ZNPBAS(JCZ)
            ROLL(IADW+NCIVAR) = ZNDZ(JCZ)
            MOBS(IADW+NCIFLG) = 0
            MOBS(IADW+NCIFLG) = KBITEC(MOBS(IADW+NCIFLG),INCQCV(JCZ),1)
            MOBS(IADW+NCIFLG) = KBITEC(MOBS(IADW+NCIFLG),INCQPA(JCZ),3)
            MOBS(IADW+NCIFLG) = KBITEC(MOBS(IADW+NCIFLG),ICQUN,12)
            IADW = IADW + NCILBO
          ENDIF
        ENDDO

        MOBS(IADO+NCINLV) = (IADW-NCILET-IADO) / NCILBO
        MOBS(IADO+NCIRLN) = NCILET + MOBS(IADO+NCINLV)*NCILBO

!--------------------------------------------------------------------

!  - 8 -  fin de la boucle sur les messages
!         ---------------------------------

      ENDDO

      RETURN
      END
