MODULE mod_intf 
!
      INTERFACE nrlocate
                FUNCTION nrlocate(xx,x)
                USE mod_kons, only : jprb, jpim
                REAL(KIND=jprb), DIMENSION(:), INTENT(IN) :: xx
                REAL(KIND=jprb), INTENT(IN) :: x
                integer(KIND=jpim) :: nrlocate
                END FUNCTION nrlocate
      END INTERFACE nrlocate
!
      INTERFACE nrspline
                SUBROUTINE nrspline(x,y,yp1,ypn,y2)
                USE mod_kons, only : jprb
                REAL(KIND=jprb), DIMENSION(:), INTENT(IN) :: x,y
                REAL(KIND=jprb), INTENT(IN) :: yp1,ypn
                REAL(KIND=jprb), DIMENSION(:), INTENT(OUT) :: y2
                END SUBROUTINE nrspline
      END INTERFACE nrspline
!
      INTERFACE nrsplint
                FUNCTION nrsplint(xa,ya,y2a,x)
                USE mod_kons, only : jprb
                REAL(KIND=jprb), DIMENSION(:), INTENT(IN) :: xa,ya,y2a
                REAL(KIND=jprb), INTENT(IN) :: x
                REAL(KIND=jprb) :: nrsplint
                END FUNCTION nrsplint
      END INTERFACE nrsplint
!
      INTERFACE nrbcuint
                SUBROUTINE nrbcuint(y,y1,y2,y12,x1l,x1u,x2l,x2u,x1,x2,ansy,ansy1,ansy2) 
                USE mod_kons, only : jprb
                REAL(KIND=jprb), DIMENSION(4), INTENT(IN) :: y,y1,y2,y12
                REAL(KIND=jprb), INTENT(IN) :: x1l,x1u,x2l,x2u,x1,x2
                REAL(KIND=jprb), INTENT(OUT) :: ansy,ansy1,ansy2
                END SUBROUTINE nrbcuint
      END INTERFACE nrbcuint
!
      INTERFACE nrtridiag
                RECURSIVE SUBROUTINE nrtridag(a,b,c,r,u)
                USE mod_kons, only : jprb, jpim
                REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: a,b,c,r
                REAL(kind=jprb), DIMENSION(:), INTENT(OUT) :: u
                END SUBROUTINE nrtridag
      END INTERFACE nrtridiag
!
      INTERFACE mygprcp1
      SUBROUTINE mygprcp1(KFLEV,PQ,PQI,PQL,PQR,PQS,PQG,PCP,PR,PKAP)
      USE mod_kons, only : jprb, jpim
      INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQ(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQI(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQL(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQS(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQG(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PCP(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PKAP(KFLEV)
      END SUBROUTINE mygprcp1
      END INTERFACE mygprcp1
!
      INTERFACE mygprcp2
      SUBROUTINE mygprcp2(KFLEV,PQ,PCP,PR,PKAP)
      USE mod_kons, only : jprb, jpim
      INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV
      REAL(KIND=jprb)   ,INTENT(IN)    :: PQ(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PCP(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PKAP(KFLEV)
      END SUBROUTINE mygprcp2
      END INTERFACE mygprcp2
!
      INTERFACE mygpxyb 
      SUBROUTINE mygpxyb(KFLEV,PVDELB,PVC,PRES,PDELP,PRDELP,PLNPR,PALPH,PRTGR,PRPRES,PRPP) 
      USE mod_kons, only: jpim, jprb
      INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV
      REAL(KIND=jprb)   ,INTENT(IN)    :: PVDELB(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PVC(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PRES(0:KFLEV)
      REAL(KIND=jprb)   ,INTENT(INOUT) :: PDELP(KFLEV)
      REAL(KIND=jprb)   ,INTENT(INOUT) :: PRDELP(KFLEV)
      REAL(KIND=jprb)   ,INTENT(INOUT) :: PLNPR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PALPH(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PRTGR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PRPRES(KFLEV)
      REAL(KIND=jprb)   ,INTENT(INOUT) :: PRPP(KFLEV)
      END SUBROUTINE mygpxyb
      END INTERFACE mygpxyb
!
      INTERFACE mygpgeo
      SUBROUTINE mygpgeo(KFLEV,PHI,PHIF,PT,PR,PLNPR,PALPH)
      USE mod_kons, only : JPIM,JPRB
      INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV
      REAL(KIND=jprb)   ,INTENT(INOUT) :: PHI(0:KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PHIF(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PT(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PLNPR(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PALPH(KFLEV)
      END SUBROUTINE mygpgeo
      END INTERFACE mygpgeo
!
      INTERFACE mygppref
      SUBROUTINE mygppref(KFLEV,PVAH,PVBH,PALPH,PRESH,PRESF)
      USE mod_kons, only: jpim, jprb
      INTEGER(KIND=jpim),INTENT(IN)    :: KFLEV
      REAL(KIND=jprb)                  :: PVAH(0:KFLEV) 
      REAL(KIND=jprb)                  :: PVBH(0:KFLEV) 
      REAL(KIND=jprb)   ,INTENT(IN)    :: PALPH(KFLEV)
      REAL(KIND=jprb)   ,INTENT(IN)    :: PRESH(0:KFLEV)
      REAL(KIND=jprb)   ,INTENT(OUT)   :: PRESF(KFLEV)
      END SUBROUTINE mygppref
      END INTERFACE mygppref
!
      INTERFACE WeightFun4
      SUBROUTINE WeightFun4(i,j) 
      USE mod_kons, only : jpim 
      INTEGER(KIND=jpim), INTENT(IN) :: i,j 
      END SUBROUTINE WeightFun4
      END INTERFACE WeightFun4
!
      INTERFACE Fnorm
      SUBROUTINE Fnorm(data,dim,max,min,mean,stdev,clabel,lverbose)
      USE mod_kons, only : jprb, jpim
      INTEGER(KIND=jpim),  intent(in)  :: dim
      REAL(KIND=jprb), intent(in)  :: data(1:dim)
      REAL(KIND=jprb), intent(out) :: max,min,mean,stdev
      LOGICAL, intent(in)   :: lverbose
      CHARACTER(len=6),intent(in) :: clabel
      END SUBROUTINE Fnorm
      END INTERFACE Fnorm
!
      INTERFACE dumpfield2grads
      SUBROUTINE dumpfield2grads(lun,nnr,nx,ny,fd) 
      USE mod_kons, only : jprm, jpim
      INTEGER(KIND=jpim),intent(in) :: lun,nnr,nx,ny
      REAL(KIND=jprm), intent(in) :: fd(nx,ny)
      END SUBROUTINE dumpfield2grads
      END INTERFACE dumpfield2grads
!
      INTERFACE connectivity
      SUBROUTINE connectivity(mask,nx,ny,vps,ncls,lpx,lpy,lprint)
      USE mod_kons, only : jpim
      INTEGER(KIND=jpim), intent(in) :: nx,ny
      LOGICAL, dimension(nx,ny), intent(in)   :: mask
      LOGICAL, intent(in) :: lpx, lpy
      LOGICAL, optional, intent(in) :: lprint
      INTEGER(KIND=jpim), dimension(nx,ny), intent (inout) :: vps
      INTEGER(KIND=jpim), intent(inout) :: ncls
      END SUBROUTINE connectivity
      END INTERFACE connectivity

END MODULE mod_intf
