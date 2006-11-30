subroutine get_boxids2(io, nx, nxny, &
                       nplonsum, nplon, &
                       platinc, ploninc, &
                       a, nra_a, nrows_a, ncols_a, &
                       jp_lat, jp_lon, &
                       boxid)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

INTEGER(KIND=JPIM), intent(in)  :: io, nx, nxny
INTEGER(KIND=JPIM), intent(in)  :: nplonsum(nx), nplon(nx)
REAL(KIND=JPRB), intent(in)     :: platinc, ploninc(nx)
INTEGER(KIND=JPIM), intent(in)  :: nra_a, nrows_a, ncols_a, jp_lat, jp_lon
REAL(KIND=JPRB), intent(in)     :: a(nra_a, 0:ncols_a)
INTEGER(KIND=JPIM), intent(out) :: boxid(nrows_a)
INTEGER(KIND=JPIM) j, jx, jy, id, ny
REAL(KIND=JPRB) zlat, zlon

do j=1,nrows_a
  zlat = a(j, jp_lat)
  zlon = a(j, jp_lon)
  if (zlon < 0) zlon = zlon + 360
  jx = max(1,min(nx,int((90-zlat+platinc)/platinc)))
  ny = nplon(jx)
  jy = max(1,min(ny,nint((zlon+ploninc(jx))/ploninc(jx))))
  id = nplonsum(jx) + jy
  boxid(j) = id
enddo

end subroutine get_boxids2
