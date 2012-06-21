      SUBROUTINE GPNORM1(PFLD,KDIM,KFIELDS,KSTGLO,KTYPE)

!**** *gpnorm1 * - Routine to calculate reproducible grid point norm

!     Purpose.
!     --------
! Routine to calculate reproducible grid point norm.

!**   Interface.
!     ----------
!        *CALL* *GPNORM1(PFLD,KDIM,KFIELDS,KSTGLO,KTYPE) *

!        Explicit arguments :
!        --------------------
!        PFLD     : if nproc is > 1 then PFLD is the distributed field
!        KDIM     : work dimension
!        KFIELDS  : number of levels
!        KSTGLO   : Offset identifying where actual work package starts
!        KTYPE    : =1 If field only contains points from real Globe
!                   =2 If field contains extension point and latitudes

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        L. Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-07-07
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGGPNORM
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,NPRINTLEV,
     &            LALLOPR
      USE YOMDIM   , ONLY : NDGL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT   ,NGPTOTG  ,
     &            NGPTOTMX
      USE YOMGPN   , ONLY : GPNAUX

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN) :: KDIM,KFIELDS,KSTGLO,KTYPE
      REAL,INTENT(IN)    :: PFLD (KDIM,KFIELDS)

      REAL ZSTOBUF(NGPTOTMX,KFIELDS)
      REAL,ALLOCATABLE :: ZCOMBUF(:,:)

      LLP = NPRINTLEV.GE.1 .OR. LALLOPR

      IGPNMASTER=1
      ICOMBFLENP=NCOMBFLEN/NPROC
      IF (ICOMBFLENP.LT.KFIELDS) THEN
        CALL ABOR1('GPNORM1: NCOMBFLEN TOO SMALL, INCREASE IT')
      ENDIF

      INMAX=KSTGLO+KDIM-1

      IF (.NOT.ALLOCATED(GPNAUX)) THEN
        ALLOCATE (GPNAUX(NGPTOTG,KFIELDS))
        IF(LLP)WRITE(NULOUT,9) 'GPNAUX   ',SIZE(GPNAUX),SHAPE(GPNAUX)
      ENDIF
      IF (NPROC.EQ.1) THEN
        IF (KTYPE.EQ.2) THEN
          IOFF=0
          DO JGL=1,NDGL
            IPTF=NSTAGP(JGL)+1
            DO JL=1,NLOENG(JGL)
              GPNAUX(IOFF+JL,:)=PFLD(IPTF+JL,:)
            ENDDO
            IOFF=IOFF+NLOENG(JGL)
          ENDDO
        ELSE
          DO JL=KSTGLO,MIN(INMAX,NGPTOT)
            GPNAUX(JL,:)=PFLD(JL-KSTGLO+1,:)
          ENDDO
        ENDIF
      ELSE
        DO JL=KSTGLO,MIN(INMAX,NGPTOT)
          ZSTOBUF(JL,:)=PFLD(JL-KSTGLO+1,:)
        ENDDO
      ENDIF

      IF (INMAX.LT.NGPTOT) RETURN

!     Send data to IGPNMASTER

      IF (NPROC.GT.1) THEN
        IGPPC=(ICOMBFLENP-1)/KFIELDS+1
        INUMCOM=(NGPTOTMX-1)/IGPPC+1
        IBUFLEN=IGPPC*KFIELDS
        ALLOCATE (ZCOMBUF(IGPPC,KFIELDS))
        DO JCOM=1,INUMCOM
          ITAG = MTAGGPNORM+MYPROC*200+JCOM
          IST=(JCOM-1)*IGPPC+1
          IEND=MIN(IST+IGPPC-1,NGPTOTMX)
          ZCOMBUF(1:IEND-IST+1,:)=ZSTOBUF(IST:IEND,:)
          CALL MPE_SEND(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IGPNMASTER),
     &                  ITAG,0,0,0,IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1(' GPNORM: ERROR IN MPE_SEND')
          ENDIF

          IF (MYPROC.EQ.IGPNMASTER) THEN
            DO JB=1,NPROCB
              DO JA=1,NPROCA

                IRCV = (JB-1)*NPROCA + JA
                ITAG = MTAGGPNORM+IRCV*200+JCOM
                CALL MPE_RECV(ZCOMBUF,IBUFLEN,MREALT,NPRCIDS(IRCV),
     &                        ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1(' GPNORM: ERROR IN MPE_RECV')
                ENDIF
                ZSTOBUF(IST:IEND,:)=ZCOMBUF(1:IEND-IST+1,:)

!             Take split latitudes into account

                IOFF = 0
                IF(JA.GT.1) THEN
                  IF( NLSTLAT(JA-1).EQ.NFRSTLAT(JA) )THEN
                    ILAST = NLSTLAT(JA-1)-1
                  ELSE
                    ILAST = NLSTLAT(JA-1)
                  ENDIF
                  DO J=1,ILAST
                    IOFF = IOFF+NLOENG(J)
                  ENDDO
                ENDIF

                IGLOFF = NPTRFRSTLAT(JA)
                IGL1 = MAX(1,NFRSTLAT(JA))
                IGL2 = MIN(NDGL,NLSTLAT(JA))
                ILEN = 0
                ILOFF = 0
                DO JGL=IGL1,IGL2
                  IGLG=IGLOFF+JGL-IGL1
                  ISTLOOP=MAX(1,IST-ILEN)
                  IENLOOP=MIN(NONL(IGLG,JB),IEND-ILEN)
                  DO JF=1,KFIELDS
!OCL NOALIAS
                    DO JLON=ISTLOOP,IENLOOP
                      GPNAUX(IOFF+ILOFF+NSTA(IGLG,JB)+JLON-1,JF)=
     &                 ZSTOBUF(ILEN+JLON,JF)
                    ENDDO
                  ENDDO
                  ILEN = ILEN + NONL(IGLG,JB)
                  ILOFF = ILOFF + NLOENG(JGL)
                ENDDO
              ENDDO
            ENDDO
          ENDIF
          CALL MPE_BARRIER(IERR)
          IF( IERR.LT.0 )THEN
            CALL ABOR1(' GPNORM: ERROR IN MPE_BARRIER')
          ENDIF
        ENDDO
        DEALLOCATE (ZCOMBUF)
      ENDIF

! Now GPNAUX contains the core region for the whole Globe organised
! from N-S and E-W

      IF (MYPROC.EQ.IGPNMASTER.OR.NPROC.EQ.1) THEN
        WRITE(NULOUT,'(A)') '    GPNORM OUTPUT'
        WRITE(NULOUT,'(4(1X,A))') 'FIELD','    AVERAGE         ',
     &   '     MIMIMUM        ','     MAXIMUM        '
        DO JFLD=1,KFIELDS
          ZAVE=GPNAUX(1,JFLD)
          ZMIN=GPNAUX(1,JFLD)
          ZMAX=GPNAUX(1,JFLD)
          DO J=2,NGPTOTG
            ZAVE=ZAVE+GPNAUX(J,JFLD)
            ZMIN=MIN(ZMIN,GPNAUX(J,JFLD))
            ZMAX=MAX(ZMAX,GPNAUX(J,JFLD))
          ENDDO
          ZAVE=ZAVE/NGPTOTG
          WRITE(NULOUT,'(1X,I5,3(1X,E21.15))') JFLD,ZAVE,ZMIN,ZMAX
        ENDDO
      ENDIF

      DEALLOCATE (GPNAUX)
      IF (LLP) WRITE(NULOUT,99) 'GPNAUX    '

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
99    FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

      RETURN
      END SUBROUTINE GPNORM1
