      SUBROUTINE SUFPG
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROCA   ,NPROCB   ,LFPOS    ,LELAM    ,
     &            LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGUN    ,NDGUX    ,NDLUN    ,
     &            NDLUX    ,NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
      USE YOMFPD   , ONLY : NFPSIZEG ,NFPSIZEL
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,
     &            RFPLA    ,RFPLO    ,RFPGM    ,RFPNORX  ,RFPNORY  ,
     &            NFPLEV   ,NFPRGPG  ,NFPRGPL  ,NFPRGPLX ,NFPHTYP  ,
     &            NFPTTYP  ,NFPQUAD  ,NMFPMAX  ,NFPROTEQ ,NFPSOTRP ,
     &            NFPGIV0  ,FPMUCEN  ,FPLOCEN  ,FPSTRET  ,FPBETA   ,
     &            FPVP00   ,FPLX     ,FPLY     ,FPLONR   ,FPLATR   ,
     &            FPLON0   ,FPLAT0   ,FPRPK    ,FPNLGINC ,RFPLA1   ,
     &            RFPLANLAT1,LFPOLE
      USE YOMGEM   , ONLY : NLOENG   ,R4JP
      USE YOMCST   , ONLY : RPI
      USE YOMLEG   , ONLY : RLATIG
      USE YOMMP    , ONLY : MYPROC   ,NUMPROCGP,NUMPROCFP,NFRSTLOFF
      USE YEMGEO   , ONLY : EDELX    ,EDELY

#ifdef DOC

!**** *SUFPG*  - INITIALIZE OUTPUT GEOMETRY (Full-POS)

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPC AND CHECKS IT.
!        COMPUTES THE COORDINATES OF OUTPUT POINTS IN THE GEOMETRY OF THE
!        TRANSFORMED SPHERE and the rotation for wind fields.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPG*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        PARDIM, YOMDIM
!        PARFPOS
!        YOMFPC, YOMFPD
!        YOMFPG, NAMFPG
!        YOMVV1, YOMGEM, YOMLEG
!        YOMCST

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls SUFPG1, SUFPG2.
!     Is called by SU0YOMB.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        940408 ORIGINAL
!        9503   K.YESSAD    - Remove useless LCUD in dummy arguments of SUNMEN.
!        9607   P.Le Moigne - Computation of NFPMAX and NMFPMAX protected.
!        9702   R.ElKhatib,V.Casse - Rotation of winds + split into SUFPG1 
!               and SUFPG2
!        9703   K. YESSAD: parallelisation of FULL-POS.
!        971024 C. Fischer - add DM computation of NUMPROCFP for Aladin
!     ------------------------------------------------------------------
#endif


      IMPLICIT LOGICAL(L)
#include "namfpg.h"

      CHARACTER*39 CL

!     IFPRGP : number of points on the (complete) output grid(s)
!     IFPIN  : number of output points inside the model area
!     ZFPxxx : fields computed on the complete output grid(s)
!     ZRFPxxx: selected points of the output grid(s)

      REAL,    ALLOCATABLE :: ZFPLA(:), ZFPLO(:)
      REAL,    ALLOCATABLE :: ZFPGM(:), ZFPNORX(:), ZFPNORY(:)
      REAL,    ALLOCATABLE :: ZRFPLA(:), ZRFPLO(:)
      REAL,    ALLOCATABLE :: ZRFPGM(:), ZRFPNORX(:), ZRFPNORY(:)
      LOGICAL, ALLOCATABLE :: LLFPIN(:)
      INTEGER, ALLOCATABLE :: INUMDOM(:)
      INTEGER, ALLOCATABLE :: ISTAGPG(:)

!-----------------------------------------------------------------------

!*       1. COMPUTE PARAMETERS OF OUTPUT GRID(S) (NAMELIST)
!           -----------------------------------------------

      CALL SUFPG1(IFPRGP)

      IF (LFPOS.AND.IFPRGP.GT.0) THEN

!*       2. COORDINATES, MAP FACTOR AND RELATIVE ROTATION MATRIXE FOR VECTORS
!           -----------------------------------------------------------------

!        2.1 Fields for the complete output grid(s)

        ALLOCATE(ZFPLA(IFPRGP))
        ALLOCATE(ZFPLO(IFPRGP))
        ALLOCATE(ZFPGM(IFPRGP))
        ALLOCATE(ZFPNORX(IFPRGP))
        ALLOCATE(ZFPNORY(IFPRGP))
        CALL SUFPG2(IFPRGP,ZFPLA,ZFPLO,ZFPGM,ZFPNORX,ZFPNORY)

!        2.2 Points inside and points outside the model area

        IF (LELAM.AND.CFPFMT.NE.'MODEL') THEN
          ALLOCATE(LLFPIN(IFPRGP))
          ZEPS=1.E-6
          ZXMAX=REAL(NDLUX-NDLUN) *EDELX
          ZYMAX=REAL(NDGUX-NDGUN) *EDELY
          IFPIN=0
          DO JI=1, IFPRGP
            IF (ZFPLA(JI).LT.-ZEPS.OR.ZFPLA(JI).GT.ZYMAX+ZEPS.OR.
     &          ZFPLO(JI).LT.-ZEPS.OR.ZFPLO(JI).GT.ZXMAX+ZEPS    ) THEN
              LLFPIN(JI)=.FALSE.
            ELSE
              LLFPIN(JI)=.TRUE.
              IFPIN=IFPIN+1
            ENDIF
          ENDDO
        ELSE
          IFPIN= IFPRGP
        ENDIF

!        2.3 Select points inside, or abort

        IF (LELAM.AND.CFPFMT.NE.'GAUSS'.AND.(IFPIN.NE.IFPRGP)) THEN
          WRITE(NULOUT,*) ' X MIN = 0., X MAX = ', ZXMAX
          WRITE(NULOUT,*) ' Y MIN = 0., Y MAX = ', ZYMAX
          INUM=1
          IERRMAX=10
          DO JI=1, IFPRGP
            IF (.NOT.LLFPIN(JI)) THEN
              WRITE(NULOUT,*) ' INDEX, X, Y = ', JI,ZFPLO(JI),ZFPLA(JI)
              INUM=INUM+1
              IF (INUM.GT.IERRMAX) THEN
                WRITE(NULOUT,*) '  ETC ...'
                EXIT
              ENDIF
            ENDIF
          ENDDO
          CALL ABOR1('THERE ARE POINTS OUT OF THE DOMAIN')
        ELSEIF (IFPIN.GT.0) THEN
          ALLOCATE(ZRFPLA(IFPIN))
          ALLOCATE(ZRFPLO(IFPIN))
          ALLOCATE(ZRFPGM(IFPIN))
          ALLOCATE(ZRFPNORX(IFPIN))
          ALLOCATE(ZRFPNORY(IFPIN))
          IF (LELAM.AND.IFPIN.NE.IFPRGP) THEN
            IP=0
            DO JI=1, IFPRGP
              IF (LLFPIN(JI)) THEN
                IP=IP+1
                ZRFPLA(IP)=ZFPLA(JI)
                ZRFPLO(IP)=ZFPLO(JI)
                ZRFPGM(IP)=ZFPGM(JI)
                ZRFPNORX(IP)=ZFPNORX(JI)
                ZRFPNORY(IP)=ZFPNORY(JI)
              ENDIF
            ENDDO
            IF (ALLOCATED(LLFPIN)) DEALLOCATE(LLFPIN)
          ELSE
            ZRFPLA=ZFPLA
            ZRFPLO=ZFPLO
            ZRFPGM=ZFPGM
            ZRFPNORX=ZFPNORX
            ZRFPNORY=ZFPNORY
          ENDIF
          DEALLOCATE(ZFPLA)
          DEALLOCATE(ZFPLO)
          DEALLOCATE(ZFPGM)
          DEALLOCATE(ZFPNORX)
          DEALLOCATE(ZFPNORY)
        ENDIF

!*       3. FILL GLOBAL/LOCAL ARRAYS
!           ------------------------

        NFPRGPG=IFPIN
        WRITE(UNIT=NULOUT,FMT='('' NFPRGPG = '',I6)') NFPRGPG

!        3.1 COMPUTATIONS OF THE QUANTITIES RFPLA, RFPLO,
!            RFPGM, RFPNORX, RFPNORY.

        IF (LMESSP) THEN

!         3.1.1 CASE DISTRIBUTED MEMORY

!         ** Allocate ftn-local DM-global arrays:

          IF (NFPRGPG.GT.0) THEN
            ALLOCATE(INUMDOM(NFPRGPG))
          ENDIF
          ALLOCATE(ISTAGPG(NDGLG))

!         ** Allocate ftn-global DM-global arrays:

          WRITE(NULOUT,'(''  '')')
          WRITE(NULOUT,'('' DM-GLOBAL ALLOCATIONS IN SUFPG '')')
          IF (NFPRGPG.GT.0) THEN
            ALLOCATE(NUMPROCFP(NFPRGPG))
            WRITE(NULOUT,9990)
     &       'NUMPROCFP',SIZE(NUMPROCFP),SHAPE(NUMPROCFP)
          ENDIF

!         ** Compute the DM-global quantity INUMDOM.

          IF (CFPFMT.EQ.'LALON'.AND.NFPDOM.GE.1) THEN
            IPTR=1
            DO J=1,NFPDOM
              DO JJPG=IPTR,NFPSIZEG(J)+IPTR-1
                INUMDOM(JJPG)=J
              ENDDO
              IPTR=IPTR+NFPSIZEG(J)
            ENDDO
          ELSEIF (CFPFMT.EQ.'LELAM'.OR.
     &            CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'MODEL') THEN
            DO JJPG=1,NFPRGPG
              INUMDOM(JJPG)=1
            ENDDO
          ENDIF

!         ** Compute the DM-global quantity RFPLA1,RFPLANLAT1.

          RFPLA1=ZRFPLA(1)
          RFPLANLAT1=ZRFPLA(NFPRGPG)

!         ** Associate to interpolation point a model grid point, the rule is
!            the following:
!            - if the Gaussian/Lobatto latitude of the north-western model
!              grid-point is between 1 and NDGLG, then take it.
!            - if the Gaussian/Lobatto latitude of the north-western model
!              grid-point is zero (Northern pole or high resolution pole),
!              add 1 to latitude (SW point instead of NW point).
!            Remarks:
!            - LELAM=.T. coded according to similar relations used in
!              the routines SUEHOW1 and ELASCAW (compute IFPLANW).
!              the differences to Arpege come from the simplified geometry.
!            - a more complicated rule has to be studied later to minimize the
!              inter-processor variance of number of interpolation points
!              for CFPFMT='GAUSS','LELAM' or 'LALON'.
!            Then define the processor treating the interpolation point 
!            (NUMPROCFP) as the processor treating the associated model 
!            grid point (NUMPROCGP).

!         computation of ISTAGPG is common to Arp and Ald.
          IROF=1
          DO JGLGLO=1,NDGLG
            ISTAGPG(JGLGLO)=IROF
            IROF=IROF+NLOENG(JGLGLO)
          ENDDO

!         computation of NUMPROCGP depends on model geometry Arp or ald.
          IF (LELAM) THEN
            DO JJPG=1,NFPRGPG

              ZFRL =ZRFPLA(JJPG)/EDELY
              ILAG =INT(ZFRL)+NDGUNG
              ILA  =ILAG-NFRSTLOFF
!         * IFPLANW: DM-global regular y-coordinate number situated 
!           immediately south of the interpolation point.
              IFPLANW=ILAG
!         * IASGPLAG: DM-global regular y-coordinate number of the
!           model grid-point which is associated to the interpolation point.
              IASGPLAG=MAX(1,MIN(NDGLG,IFPLANW))
!         * IASGPLOG: x-coordinate number of the point of y-coord. number 
!           IASGPLAG, immediately west to the interpolation point.
              ZFRL  =ZRFPLO(JJPG)/EDELX
              IAXNW =INT(ZFRL)+NDLUNG
              IASGPLOG=MAX(NDLUNG,MIN(IAXNW,NDLUXG))
              
              NUMPROCFP(JJPG)=NUMPROCGP(ISTAGPG(IASGPLAG)+IASGPLOG-1)

            ENDDO
          ELSE
            DO JJPG=1,NFPRGPG

              IZLAT =INT(R4JP*(0.5*RPI-ZRFPLA(JJPG))+0.75)-NFRSTLOFF
              IZLATG=IZLAT+NFRSTLOFF
              ILA   =IZLAT
     &              +NINT(SIGN(0.5,RLATIG(IZLATG)-ZRFPLA(JJPG))-1.5)
              ILAG  =ILA+NFRSTLOFF
!         * IFPLANW: DM-global Gaussian/Lobatto latitude number situated 
!           immediately north of the interpolation point.
              IFPLANW=ILAG+1
!         * IASGPLAG: DM-global Gaussian/Lobatto latitude number of the
!           model grid-point which is associated to the interpolation point.
              IASGPLAG=MAX(1,MIN(NDGLG,IFPLANW))
!         * IASGPLOG: Longitude number of the point of latitude number 
!           IASGPLAG, immediately west to the interpolation point.
              ZLOO = MOD(ZRFPLO(JJPG),2.*RPI)
              ZLSDEPI=REAL(NLOENG(IASGPLAG))/(2.*RPI)
              IASGPLOG=INT(ZLOO*ZLSDEPI)
              IASGPLOG=IASGPLOG+NLOENG(IASGPLAG)*MAX(0,1-ABS(IASGPLOG))

              NUMPROCFP(JJPG)=NUMPROCGP(ISTAGPG(IASGPLAG)+IASGPLOG-1)

            ENDDO
          ENDIF

!         ** Now compute for the current processor MYPROC:
!            - the total number of interpolation points NFPRGPL treated.
!            - the number of interpolation points NFPSIZEL(jdom) treated
!              for the sub-domain number jdom.

          DO JDOM=1,NFPDOM
            NFPSIZEL(JDOM)=0
          ENDDO

          IFPRGPL=0
          DO JJPG=1,NFPRGPG
            IF (NUMPROCFP(JJPG).EQ.MYPROC) THEN
              IFPRGPL=IFPRGPL+1
              NFPSIZEL(INUMDOM(JJPG))=NFPSIZEL(INUMDOM(JJPG))+1
            ENDIF
          ENDDO
          NFPRGPL=IFPRGPL

!         ** Compute for the processors other than MYPROC the total number 
!            of interpolation points IFPRGPL treated, then compute the maximum
!            value NFPRGPLX reached by all the IFPRGPL.

          NFPRGPLX=NFPRGPL

          DO JROCA=1,NPROCA
            DO JROCB=1,NPROCB
              IPROC=(JROCB-1)*NPROCA+JROCA
              IF (IPROC.NE.MYPROC) THEN
                IFPRGPL=0
                DO JJPG=1,NFPRGPG
                  IF (NUMPROCFP(JJPG).EQ.IPROC) THEN
                    IFPRGPL=IFPRGPL+1
                  ENDIF
                ENDDO
                NFPRGPLX=MAX(NFPRGPLX,IFPRGPL)
              ENDIF
            ENDDO
          ENDDO

!         ** Allocate the ftn-global DM-local arrays dimensioned with NFPRGPL:

          WRITE(NULOUT,'(''  '')')
          WRITE(NULOUT,'('' DM-LOCAL ALLOCATIONS IN SUFPG '')')
          IF (NFPRGPL.GT.0) THEN
            ALLOCATE(RFPLA(NFPRGPL))
            WRITE(NULOUT,9990) 'RFPLA    ',SIZE(RFPLA  ),SHAPE(RFPLA  )
            ALLOCATE(RFPLO(NFPRGPL))
            WRITE(NULOUT,9990) 'RFPLO    ',SIZE(RFPLO  ),SHAPE(RFPLO  )
            ALLOCATE(RFPGM(NFPRGPL))
            WRITE(NULOUT,9990) 'RFPGM    ',SIZE(RFPGM  ),SHAPE(RFPGM  )
            ALLOCATE(RFPNORX(NFPRGPL))
            WRITE(NULOUT,9990) 'RFPNORX  ',SIZE(RFPNORX),SHAPE(RFPNORX)
            ALLOCATE(RFPNORY(NFPRGPL))
            WRITE(NULOUT,9990) 'RFPNORY  ',SIZE(RFPNORY),SHAPE(RFPNORY)
          ENDIF

!         ** Copy DM-global geometrical arrays into DM-local geometrical arrays.

          IF (NFPRGPL.GT.0) THEN
            IPL=0
            DO JJPG=1,NFPRGPG
              IF (NUMPROCFP(JJPG).EQ.MYPROC) THEN
                IPL=IPL+1
                RFPLA(IPL)=ZRFPLA(JJPG)
                RFPLO(IPL)=ZRFPLO(JJPG)
                RFPGM(IPL)=ZRFPGM(JJPG)
                RFPNORX(IPL)=ZRFPNORX(JJPG)
                RFPNORY(IPL)=ZRFPNORY(JJPG)
              ENDIF
            ENDDO
          ENDIF

!         ** Deallocate ftn-local DM-global arrays:

          DEALLOCATE(INUMDOM)
          DEALLOCATE(ZRFPLA)
          DEALLOCATE(ZRFPLO)
          DEALLOCATE(ZRFPGM)
          DEALLOCATE(ZRFPNORX)
          DEALLOCATE(ZRFPNORY)
          DEALLOCATE(ISTAGPG)

        ELSE

!         3.1.2 CASE NOT DISTRIBUTED MEMORY

!         ** Define NFPRGPL, here equal to NFPRGPG.

          NFPRGPL=NFPRGPG
          NFPRGPLX=NFPRGPG

!         ** Define NFPSIZEL, here equal to NFPSIZEG.

          DO JDOM=1,NFPDOM
            NFPSIZEL(JDOM)=NFPSIZEG(JDOM)
          ENDDO

!         ** Allocate ftn-global arrays dimensioned with NFPRGPG:

          WRITE(NULOUT,'(''  '')')
          WRITE(NULOUT,'('' ALLOCATIONS IN SUFPG '')')
          IF (NFPRGPG.GT.0) THEN
            ALLOCATE(RFPLA(NFPRGPG))
            WRITE(NULOUT,9990) 'RFPLA    ',SIZE(RFPLA  ),SHAPE(RFPLA  )
            ALLOCATE(RFPLO(NFPRGPG))
            WRITE(NULOUT,9990) 'RFPLO    ',SIZE(RFPLO  ),SHAPE(RFPLO  )
            ALLOCATE(RFPGM(NFPRGPG))
            WRITE(NULOUT,9990) 'RFPGM    ',SIZE(RFPGM  ),SHAPE(RFPGM  )
            ALLOCATE(RFPNORX(NFPRGPG))
            WRITE(NULOUT,9990) 'RFPNORX  ',SIZE(RFPNORX),SHAPE(RFPNORX)
            ALLOCATE(RFPNORY(NFPRGPG))
            WRITE(NULOUT,9990) 'RFPNORY  ',SIZE(RFPNORY),SHAPE(RFPNORY)
          ENDIF

!         ** Compute the quantities RFPLA, RFPLO, RFPGM, RFPNORX and RFPNORY.

          RFPLA=ZRFPLA
          RFPLO=ZRFPLO
          RFPGM=ZRFPGM
          RFPNORX=ZRFPNORX
          RFPNORY=ZRFPNORY

!         ** Compute the DM-global quantity RFPLA1,RFPLANLAT1.

          RFPLA1=RFPLA(1)
          RFPLANLAT1=RFPLA(NFPRGPG)

!         ** Deallocate ftn-local DM-global arrays:

          DEALLOCATE(ZRFPLA)
          DEALLOCATE(ZRFPLO)
          DEALLOCATE(ZRFPGM)
          DEALLOCATE(ZRFPNORX)
          DEALLOCATE(ZRFPNORY)

        ENDIF

!        3.2 ADDITIONAL PRINTS.

        IF (NFPDOM.GT.0) THEN
          WRITE(NULOUT,'(''  '')')
          WRITE(UNIT=NULOUT,FMT='('' NFPRGPL = '',I6)') NFPRGPL
        ENDIF

      ENDIF

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUFPG
