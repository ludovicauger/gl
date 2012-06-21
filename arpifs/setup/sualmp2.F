      SUBROUTINE SUALMP2


      USE YOMCT0   , ONLY : NCONF    ,NPROCB   ,NPROCNPH ,NPRINTLEV,
     &            LIOLPOL  ,LFPOS    ,LMESSP   ,LALLOPR  ,LELAM
      USE YOMDIM   , ONLY : NDGLL    ,NDGSA    ,NDGSAG   ,NDGSAL   ,
     &            NDGEN    ,NDGENG   ,NDGENL   ,NFLEVG   ,NSMAX    ,
     &            NSPOLEGL ,NLEI3    ,NUMP     ,NUMCP    ,NMSMAX
      USE YOMNMIA  , ONLY : LNMIDB
      USE YOMMP    , ONLY : NPHASE   ,NUMPROCGP,NUMVMO   ,NUMVMOJB ,
     &            MYLATS   ,NVMODIST ,NSLCORE  ,NFPCORE
      USE YOMLAP   , ONLY : MYMS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGT0B  , ONLY : NLENGB   ,NPNTGTB0 ,NPNTGTB1
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMTEND  , ONLY : GTENDU   ,GTENDV   ,GTENDT   ,GTNDPS
      USE YOMLEG   , ONLY : RPNM
      USE YOMINI   , ONLY : NEINI

#ifdef DOC

!**** *SUALMP2 * - Routine to allocate space for some distributed memory arrays

!     Purpose.
!     --------
!           Allocate space for MYLATS, MYNVMO, and MYMS

!**   Interface.
!     ----------
!        *CALL* *SUALMP2*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS,
!         allocation of NFPCORE.
!        K. YESSAD (APRIL 1997): add NUMPROCGP.
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      IF (LMESSP) THEN
        ALLOCATE(MYLATS(NDGSAL:NDGENL))
      ELSE
        ALLOCATE(MYLATS(NDGSAG:NDGENG))
      ENDIF
      IF(LLP)WRITE(IU,9) 'MYLATS   ',SIZE(MYLATS   ),SHAPE(MYLATS   )

      LLVAR=NCONF/100.NE.0.AND.NCONF/100.NE.2
      LLDONMI=NEINI.NE.0.AND.NEINI.NE.2
      IF (LLDONMI) THEN
        IF (LLVAR) THEN
          INVMODMXPP=MAX(MAXVAL(NUMVMO),MAXVAL(NUMVMOJB))
        ELSE
          INVMODMXPP=MAXVAL(NUMVMO)
        ENDIF
        ALLOCATE(NVMODIST(INVMODMXPP,NPROCB))
        IF(LLP)WRITE(IU,9) 'NVMODIST ',SIZE(NVMODIST ),SHAPE(NVMODIST )
      ENDIF
      ALLOCATE(MYMS(NUMCP))
      IF(LLP)WRITE(IU,9) 'MYMS     ',SIZE(MYMS     ),SHAPE(MYMS     )
      IF (LMESSP) THEN
        ISMAX=MAX(NSMAX,NMSMAX)
        ALLOCATE(NPNTGTB0(0:ISMAX,NDGLL))
        IF(LLP)WRITE(IU,9) 'NPNTGTB0 ',SIZE(NPNTGTB0 ),SHAPE(NPNTGTB0 )
        ALLOCATE(NPNTGTB1(NUMP,NDGSA:NDGEN))
        IF(LLP)WRITE(IU,9) 'NPNTGTB1 ',SIZE(NPNTGTB1 ),SHAPE(NPNTGTB1 )
        IF (NPHASE.GT.1) THEN
          ALLOCATE(NLENGB(NPROCNPH,NPROCNPH))
          IF(LLP)WRITE(IU,9) 'NLENGB   ',SIZE(NLENGB),SHAPE(NLENGB)
        ENDIF
      ENDIF

      IF (LMESSP.AND.LFPOS) THEN
        ALLOCATE(NUMPROCGP(NGPTOTG))
        IF(LLP)WRITE(IU,9) 'NUMPROCGP',SIZE(NUMPROCGP),SHAPE(NUMPROCGP)
      ENDIF

      IF (LMESSP) THEN
        ALLOCATE(NSLCORE(NGPTOT))
        IF(LLP)WRITE(IU,9) 'NSLCORE  ',SIZE(NSLCORE  ),SHAPE(NSLCORE  )
        IF (LFPOS) THEN
          ALLOCATE(NFPCORE(NGPTOT))
          IF(LLP)WRITE(IU,9) 'NFPCORE  ',SIZE(NFPCORE ),SHAPE(NFPCORE )
        ENDIF
        IF (LNMIDB) THEN
          ALLOCATE(GTENDU(NGPTOT,NFLEVG))
          IF(LLP)WRITE(IU,9) 'GTENDU   ',SIZE(GTENDU   ),SHAPE(GTENDU  )
          ALLOCATE(GTENDV(NGPTOT,NFLEVG))
          IF(LLP)WRITE(IU,9) 'GTENDV   ',SIZE(GTENDV   ),SHAPE(GTENDV  )
          ALLOCATE(GTENDT(NGPTOT,NFLEVG))
          IF(LLP)WRITE(IU,9) 'GTENDT   ',SIZE(GTENDT   ),SHAPE(GTENDT  )
          ALLOCATE(GTNDPS(NGPTOT))
          IF(LLP)WRITE(IU,9) 'GTNDPS   ',SIZE(GTNDPS   ),SHAPE(GTNDPS  )
        ENDIF
      ENDIF
      IF (.NOT.(NCONF.EQ.911.OR.NCONF.EQ.912.OR.LIOLPOL.OR.LELAM)) THEN
        ALLOCATE(RPNM(NLEI3,NSPOLEGL))
        IF(LLP)WRITE(IU,9) 'RPNM     ',SIZE(RPNM     ),SHAPE(RPNM     )
      ENDIF

!     ------------------------------------------------------------------
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUALMP2
