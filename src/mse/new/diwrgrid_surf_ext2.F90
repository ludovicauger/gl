SUBROUTINE DIWRGRID_SURF_EXT2(KIOPROC,KNUM,KIND,KDIM,PREAL,LD_GATHERV)

!**** *DIWRGRID_SURF_EXT*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT) FOR
!                            EXTERNALISED SURFACE

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *DIWRGRID_SURF_EXT(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        The grid point fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 98-03-13 VALPARAISO team
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PREAL does not contain polar values any longer, and non polar
!            values are stored from its element 1 in all cases.
!          - removal of dummy argument LDWRMO.
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Seity       17-Nov-2008 bf for procs dealing with E-zone only
!        P.Marguinaud  11-Sep-2012 Handle NPROC==1 case
!     ------------------------------------------------------------------

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MODD_IO_SURF_ARO, ONLY : NLUOUT, MYPROC, NSTA     ,NONL,&
     & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NPRCIDS ,NGPSET2PE, &
     & M_BARRINC_DIWRGRID,MTAGDISTGP, &
     & NLOENG, NGPTOT, NGPTOTL, &
     & N_REGIONS ,N_REGIONS_NS ,NPRINTLEV,NPROC,N_REGIONS_EW, &
     & NDGLG,NDGUXG,NDLON,&
     & RDISTR_E    
!USE YOMLUN   , ONLY : NULOUT
!USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,&
! & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NPRCIDS ,NGPSET2PE, &
! & M_BARRINC_DIWRGRID
!USE YOMTAG   , ONLY : MTAGDISTGP
!USE YOMGEM   , ONLY : NLOENG, NGPTOT, NGPTOTG, NGPTOTMX, NGPTOTL
!USE YOMCT0   , ONLY : N_REGIONS ,N_REGIONS_NS ,NPRINTLEV,NPROC
!USE YOMDIM   , ONLY : NDGLG,NDGUXG,NDLON
!USE YOMTRANS , ONLY : RDISTR_E
USE MPL_MODULE,ONLY : MPL_GATHERV, MPL_BARRIER, MPL_SEND, MPL_RECV
USE OML_MOD  , ONLY : OML_IN_PARALLEL
IMPLICIT NONE

INTEGER,INTENT(IN)    :: KDIM 
INTEGER,INTENT(IN)    :: KIOPROC 
INTEGER,INTENT(IN)    :: KNUM 
INTEGER,INTENT(IN)    :: KIND 
REAL,INTENT(INOUT)    :: PREAL(KDIM)
LOGICAL, INTENT(IN), OPTIONAL    :: LD_GATHERV

!     ------------------------------------------------------------------

LOGICAL                          :: LL_GATHERV
REAL,ALLOCATABLE    :: ZFLD(:)
INTEGER,ALLOCATABLE :: IRECVCOUNTS(:)

INTEGER,SAVE :: ICALLCNT = 0
INTEGER :: IBARRINC

INTEGER ::  IGL1, IGL2, IGLOFF, ILAST, ILEN, ILENB, ILOFF, IOFF, IRCV, &
     & J, JA, JB, JGL, JLON, IPROCNS, IE, IPTE, IGPTOT, ITAG
CHARACTER(LEN=22), PARAMETER :: CLDIWRGRID_SURF_EXT(0:1) = &
     & (/'DIWRGRID_SURF_EXT>SEND','DIWRGRID_SURF_EXT<RECV'/)
REAL :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK(CLDIWRGRID_SURF_EXT(KIND),0,ZHOOK_HANDLE)

IF (NPROC == 1) THEN
  IF (LHOOK) CALL DR_HOOK(CLDIWRGRID_SURF_EXT(KIND),1,ZHOOK_HANDLE)
  RETURN
ENDIF

!     ------------------------------------------------------------------

LL_GATHERV = .FALSE.
IF (PRESENT(LD_GATHERV)) LL_GATHERV = LD_GATHERV

! Compute number of processors dealing only with E-Zone exclusively (not surfex)

IPROCNS=N_REGIONS_NS
IF ( N_REGIONS_NS == NPROC ) THEN
   IPTE=0
   IE=INT(RDISTR_E*(NDGLG-NDGUXG))*NDLON
   DO JA = NPROC,1,-1
      IPTE=IPTE+NGPTOTL(JA,1)  
      IF (IPTE <= IE) THEN
         IPROCNS=IPROCNS-1
      ENDIF
   ENDDO
ENDIF

IF (LL_GATHERV .AND. NPROC /= IPROCNS*N_REGIONS_EW) THEN
   LL_GATHERV = .FALSE. ! Sorry: Must be reset to FALSE as not all PEs participate -- avoids deadlock
ENDIF

IBARRINC = M_BARRINC_DIWRGRID
ILEN=NGPTOT

!WRITE(0,*)'sous diwrgrid_surfext'
!WRITE(0,*)'NLUOUT=',NLUOUT
!WRITE(0,*)'MYPROC=',MYPROC
!WRITE(0,*)'NSTA =',NSTA
!WRITE(0,*)'NONL =',NONL
!WRITE(0,*)'NPTRFRSTLAT =',NPTRFRSTLAT
!WRITE(0,*)'NFRSTLAT =',NFRSTLAT
!WRITE(0,*)'NLSTLAT =',NLSTLAT
!WRITE(0,*)'NPRCIDS =',NPRCIDS
!WRITE(0,*)'NGPSET2PE =',NGPSET2PE
!WRITE(0,*)'M_BARRINC_DIWRGRID =',M_BARRINC_DIWRGRID
!WRITE(0,*)'MTAGDISTGP =',MTAGDISTGP
!WRITE(0,*)'NLOENG =',NLOENG
!WRITE(0,*)'NGPTOT =',NGPTOT
!WRITE(0,*)'NGPTOTL =',NGPTOTL
!WRITE(0,*)'N_REGIONS =',N_REGIONS
!WRITE(0,*)'N_REGIONS_NS =',N_REGIONS_NS
!WRITE(0,*)'NPRINTLEV =',NPRINTLEV
!WRITE(0,*)'NPROC =',NPROC
!WRITE(0,*)'NDGLG =',NDGLG
!WRITE(0,*)'NDGUXG =',NDGUXG
!WRITE(0,*)'NDLON =',NDLON
!WRITE(0,*)'RDISTR_E =',RDISTR_E

IF (KIND == 0) THEN

!     send fields to output node  :  KIOPROC

   IF (LL_GATHERV) THEN
      CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
           & CDSTRING='DIWRGRID_SURF_EXT>SEND:')
   ELSE
      IF (NGPTOT > 0) THEN

         ILEN=NGPTOT
         ITAG=MTAGDISTGP+KNUM
         IF(KIOPROC /= MYPROC)THEN
            CALL MPL_SEND(PREAL(1:ILEN),KDEST=NPRCIDS(KIOPROC),KTAG=ITAG, &
                 & CDSTRING='DIWRGRID_SURF_EXT:')  
            IF (NPRINTLEV == 2) THEN
               WRITE(NLUOUT,*) 'DIWRGRID : send gridpoint field',&
                    & ' num ',KNUM,' from ',MYPROC,' to ',KIOPROC,&
                    & ' with tag ',ITAG  
            ENDIF
         ENDIF
      ENDIF
   ENDIF

ELSE IF (KIND == 1) THEN

!     KIOPROC receives gridpoint field

  ALLOCATE(IRECVCOUNTS(1:SUM(N_REGIONS(1:N_REGIONS_NS))))
  IRECVCOUNTS(:) = 0

  ILENB = 0
  DO JA=1,IPROCNS
     DO JB=1,N_REGIONS(JA)
        IRCV=NGPSET2PE(JA,JB)
        IGPTOT = NGPTOTL(JA,JB)
        IRECVCOUNTS(IRCV) = IGPTOT
        IF (LL_GATHERV) THEN
           ILENB = ILENB + IGPTOT
        ELSE
           ILENB = MAX(ILENB, IGPTOT)
        ENDIF
     ENDDO
  ENDDO

  ALLOCATE(ZFLD(1:ILENB))

  IF (LL_GATHERV) THEN
     CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
          & PRECVBUF=ZFLD, KRECVCOUNTS=IRECVCOUNTS, &
          & CDSTRING='DIWRGRID_SURF_EXT<RECV:')
  ENDIF

  DO JA=1,IPROCNS
    DO JB=1,N_REGIONS(JA)
      IRCV=NGPSET2PE(JA,JB)
      IGPTOT=IRECVCOUNTS(IRCV)
      
      IF (.not.LL_GATHERV) THEN
         IF (IRCV /= KIOPROC) THEN
            IF (IGPTOT > 0) THEN
               ITAG=MTAGDISTGP+KNUM
               CALL MPL_RECV(ZFLD(1:ILENB),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
                    & CDSTRING='DIWRGRID_SURF_EXT:')
               IF (NPRINTLEV == 2) THEN
                  WRITE(NLUOUT,*) 'DIWRGRID : recv gridpoint field',&
                       & ' num ',KNUM,' from ',IRCV,' to ',KIOPROC,&
                       & ' with tag ',ITAG  
               ENDIF
            ENDIF
         ELSE
            DO J=1,NGPTOT
               ZFLD(J)=PREAL(J)
            ENDDO
         ENDIF
      ENDIF

      IGLOFF=NPTRFRSTLAT(JA)
      IGL1  = NFRSTLAT(JA)
      IGL2  = NLSTLAT(JA)
      IOFF=0
      IF (JA > 1) THEN
        IF (NLSTLAT(JA-1) == NFRSTLAT(JA)) THEN
          ILAST=NLSTLAT(JA-1)-1
        ELSE
          ILAST=NLSTLAT(JA-1)
        ENDIF
        DO J=NFRSTLAT(1),ILAST
          IOFF=IOFF+NLOENG(J)
        ENDDO
      ENDIF
      IF (LL_GATHERV) THEN
         ILEN=SUM(IRECVCOUNTS(1:IRCV))-IGPTOT
      ELSE
         ILEN=0
      ENDIF
      ILOFF=0
      DO JGL=IGL1,IGL2
        DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
          PREAL(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=&
           & ZFLD(ILEN+JLON)  
        ENDDO
        ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
        ILOFF=ILOFF + NLOENG(JGL)
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(ZFLD)
  DEALLOCATE(IRECVCOUNTS)

ENDIF

IF (LL_GATHERV .AND. IBARRINC > 0) THEN
   !-- Stop flooding by preventing the "runaway" senders i.e. non-ROOTs
   !   in MPL_GATHERV() to get too much ahead of the ROOT-receiver
   IF (OML_IN_PARALLEL()) THEN
      CALL MPL_BARRIER(CDSTRING='DIWRGRID_SURF_EXT:')
   ELSE
      ICALLCNT = ICALLCNT + 1
      IF (MOD(ICALLCNT,IBARRINC) == 0) THEN
         CALL MPL_BARRIER(CDSTRING='DIWRGRID_SURF_EXT:')
         ICALLCNT = 0
      ENDIF
   ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK(CLDIWRGRID_SURF_EXT(KIND),1,ZHOOK_HANDLE)
END SUBROUTINE DIWRGRID_SURF_EXT2
