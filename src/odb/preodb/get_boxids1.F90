subroutine get_boxids1(io, nx, ny, nxny, &
                       platinc, ploninc, &
                       a, nra_a, nrows_a, ncols_a, &
                       jp_lat, jp_lon, &
                       boxid)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

INTEGER(KIND=JPIM), intent(in)  :: io, nx, ny, nxny
REAL(KIND=JPRB), intent(in)     :: platinc, ploninc
INTEGER(KIND=JPIM), intent(in)  :: nra_a, nrows_a, ncols_a, jp_lat, jp_lon
REAL(KIND=JPRB), intent(in)     :: a(nra_a, 0:ncols_a)
INTEGER(KIND=JPIM), intent(out) :: boxid(nrows_a)
INTEGER(KIND=JPIM) j, jx, jy, id
REAL(KIND=JPRB) zlat, zlon

do j=1,nrows_a
  zlat = a(j, jp_lat)
  zlon = a(j, jp_lon)
  if (zlon < 0) zlon = zlon + 360
  jx = max(1,min(nx,int((90-zlat+platinc)/platinc)))
  jy = max(1,min(ny,nint((zlon+ploninc)/ploninc)))
  id = (jx - 1) * ny + jy
  boxid(j) = id
enddo

end subroutine get_boxids1
