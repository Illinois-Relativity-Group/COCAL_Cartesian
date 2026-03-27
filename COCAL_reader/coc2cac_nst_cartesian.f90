!_____________________________________________________________________________
!
!    CACTUS READER OF COCAL BHT ID IN WAVELESS FORMALISM 
!_____________________________________________________________________________
!
include './phys_constant.f90'
include './def_matter_parameter.f90'
include './def_quantities.f90'
include './def_bh_parameter.f90'
include './def_bht_parameter.f90'

include './make_array_2d.f90'
include './make_array_3d.f90'
include './grid_parameter.f90'
include './interface_modules_cartesian.f90'
include './coordinate_grav_r.f90'
include './coordinate_grav_theta.f90'
include './coordinate_grav_phi.f90'
include './coordinate_grav_extended.f90'
include './trigonometry_grav_theta.f90'
include './trigonometry_grav_phi.f90'
!include './read_bht_parameter.f90'
!include './calc_bht_excision_radius.f90'
include './interface_IO_input_CF_grav_export.f90'
include './interface_IO_input_WL_grav_export_hij.f90'
include './interface_IO_input_grav_export_Kij.f90'
include './IO_input_CF_grav_export.f90'
include './IO_input_WL_grav_export_hij.f90'
include './IO_input_grav_export_Kij.f90'
include './interface_IO_input_CF_star_export.f90'
include './IO_input_CF_star_export.f90'
include './interface_IO_input_matter_BHT_export.f90'
include './IO_input_matter_BHT_export.f90'
include './interface_invhij_WL_export.f90'
include './invhij_WL_export.f90'
include './interface_index_vec_down2up_export.f90'
include './index_vec_down2up_export.f90'
include './interface_interpo_gr2fl_metric_CF_export.f90'
include './interpo_gr2fl_metric_CF_export.f90'
include './interface_interpo_gr2fl_export.f90'
include './interpo_gr2fl_export.f90'
include './interpo_gr2cgr_4th.f90'
include './interpo_fl2cgr_4th_export.f90'
include './interface_interpo_lag4th_2Dsurf.f90'
include './interpo_lag4th_2Dsurf.f90'
include './lagint_4th.f90'

include './peos_lookup.f90'

!include './read_parameter_cactus.f90'
include './def_peos_parameter_NS.f90'
include './def_peos_parameter_disk.f90'
include './peos_initialize_NS.f90'
include './peos_initialize_disk.f90'
include './peos_q2hprho_NS.f90'
include './peos_q2hprho_disk.f90'
!
!___________________________________________________

PROGRAM coc2cac
  use phys_constant
  use grid_parameter
  use interface_modules_cartesian
  use coordinate_grav_r
  use coordinate_grav_phi
  use coordinate_grav_theta
  use coordinate_grav_extended
  use trigonometry_grav_theta
  use trigonometry_grav_phi
  use interface_IO_input_CF_grav_export
  use interface_IO_input_WL_grav_export_hij
  use interface_IO_input_grav_export_Kij
  use interface_IO_input_CF_star_export
  use interface_invhij_WL_export
  use interface_index_vec_down2up_export
  use interface_IO_input_matter_BHT_export
  use def_peos_parameter_NS
  use def_peos_parameter_disk


  implicit none

  integer :: iAB, ix, iy, iz, res, i, file_unit
  character(30) :: char1, filename, temp_str
  character*400 :: dir_path
  real(8) :: xcac, ycac, zcac
  real(8) :: xcoc, ycoc, zcoc, rcoc
  real(8) :: emdgca, omegca
  real(8) :: emdca,  omefca, psica,  alphca, psi4ca, psif4ca
  real(8) :: bvxdca, bvydca, bvzdca, bvxuca, bvyuca, bvzuca
  real(8) :: hxxdca, hxydca, hxzdca, hyydca, hyzdca, hzzdca
  real(8) :: hxxuca, hxyuca, hxzuca, hyyuca, hyzuca, hzzuca
  real(8) :: hca, preca, rhoca, eneca, epsca
  real(8) :: hdca, predca, rhogca, enedca, epsdca 

  real(8) :: kxxca, kxyca, kxzca, kyyca, kyzca, kzzca
  real(8) :: vxu, vyu, vzu
  real(8) :: bxcor, bycor, bzcor, bvxufca, bvyufca, bvzufca, psifca, alphfca
  real(8) :: gxx1, gxy1, gxz1, gyy1, gyz1, gzz1, kxx1, kxy1, kxz1, kyy1, kyz1, kzz1
  real(8) :: ome, ber, radi, rexc

  real(long) :: x_min, x_max, y_min, y_max, z_min, z_max
  real(long) :: dx, dy, dz
!
  real(8), pointer :: emd(:,:,:), omef(:,:,:), rs(:,:)
  real(8), pointer :: emdg(:,:,:) , omeg(:,:,:)
 
  real(long), pointer :: x_cart(:), y_cart(:), z_cart(:)


!real(long), pointer :: rho_arr(:,:,:) (In bht)

!

    call get_command_argument(1, temp_str)
    read(temp_str,*) x_min

    call get_command_argument(2, temp_str)
    read(temp_str,*) x_max

    call get_command_argument(3, temp_str)
    read(temp_str,*) y_min

    call get_command_argument(4, temp_str)
    read(temp_str,*) y_max

    call get_command_argument(5, temp_str)
    read(temp_str,*) z_min

    call get_command_argument(6, temp_str)
    read(temp_str,*) z_max

    call get_command_argument(7, temp_str)
    read(temp_str,*) res

    allocate(x_cart(res))
    allocate(y_cart(res))
    allocate(z_cart(res))

    dx = (x_max - x_min) / (res - 1)
    dy = (y_max - y_min) / (res - 1)
    dz = (z_max - z_min) / (res - 1)

    do i = 1, res
      x_cart(i) = x_min + (i - 1) * dx
      y_cart(i) = y_min + (i - 1) * dy
      z_cart(i) = z_min + (i - 1) * dz
    end do

    write(*,*) "Cartesian grid points generated from ", x_min, " to ", x_max, " with resolution ", res
  

  write(*,*) "Reading initial data from oscar..."

  write(*,*) "Reading initial data from..."
  open(70,file='PATH2ID.txt',status='old')
  read(70,'(i1)') iAB
  read(70,'(a400)') dir_path
  close(70)
  write(*,*) dir_path 

! -- Read parameters
  call read_parameter_cactus(dir_path)
  call peos_initialize_NS(dir_path)
  call peos_initialize_disk(dir_path)


  write(*,*) 'nrf, ntf, npf, nrg, ntg, npg from rnspar =', nrf, ntf, npf, nrg, ntg, npg
  write(*,*) 'rgin, rgmid, rgout =', rgin, rgmid, rgout
  !call read_bht_parameter_cactus(dir_path)
  !call calc_bht_excision_radius


  call read_grid_2col(trim(dir_path)//"/grid_clean_2col.dat", nrg, drg(1:nrg), rg(1:nrg))
  
  
  call grid_theta
  call trig_grav_theta
  call grid_phi
  call allocate_trig_grav_mphi
  call trig_grav_phi
  call grid_extended




  allocate (  emd(0:nrf,0:ntf,0:npf))
  allocate ( omef(0:nrf,0:ntf,0:npf))
  allocate ( rs(0:ntf,0:npf))

  allocate ( emdg(0:nrg,0:ntg,0:npg))
  allocate ( omeg(0:nrg,0:ntg,0:npg))



  emdg  = 0.0d0
  omeg  = 0.0d0
  emd=0.0d0;  rs  =0.0d0;  omef=0.0d0
  
  
  call IO_input_matter_BHT_export(trim(dir_path)//"/rnsgra_3D_NST.las",emdg,omeg,ome,ber,radi)
  call IO_input_CF_star_export(trim(dir_path)//"/rnsflu_3D.las",emd,rs,omef,ome,ber,radi)



  write(6,'(2e20.12)') emd(0,0,0),  omef(0,0,0)   ! NS
  write(6,'(2e20.12)') emdg(0,0,0), omeg(0,0,0)   ! Disk
  write(6,'(3e20.12)') ome, ber, radi  
  
  !filename = "data.txt"
  filename = "data_axisym.txt"

  open(unit=file_unit, file=filename, status='replace', action='write')
  write(file_unit, '(1p,31A25)') &
   '#','x', 'y', 'z', 'rho_ns', 'rho_disk'
  
do ix = 1, res
  do iy = 1, res
    do iz = 1, res
      !print *, "Point (", x_cart(ix), ", ", y_cart(iy), ", ", z_cart(iz), ")"  

  !write(6,'(a56)', ADVANCE = "NO") "Give cartesian coordinates (x,y,z) separated by a space:"
  !read(5,*) xcac,ycac,zcac
      xcac = x_cart(ix)
      ycac = y_cart(iy)
      zcac = z_cart(iz)
  !write(6,'(a23,3e20.12)') "Point given wrt CACTUS:", xcac,ycac,zcac

      xcoc = xcac/(radi)
      ycoc = ycac/(radi)
      zcoc = zcac/(radi)
  !write(6,'(a23,3e20.12)') "Point given wrt COCAL:", xcoc,ycoc,zcoc
      rcoc = dsqrt(xcoc*xcoc + ycoc*ycoc + zcoc*zcoc)


  
      call interpo_fl2cgr_4th_export(emd  , emdca   , xcoc, ycoc, zcoc, rs)
  
      call interpo_gr2cgr_4th(emdg, emdgca, xcoc, ycoc, zcoc)
      call interpo_gr2cgr_4th(omeg, omegca, xcoc, ycoc, zcoc)
      if (dabs(emdca) > 1.0d-14) then
        vxu = bxcor/alphfca 
        vyu = bycor/alphfca
        vzu = bzcor/alphfca
      else
        emdca=0.0d0
        vxu=0.0d0; vyu=0.0d0; vzu=0.0d0
      end if

      if (dabs(emdgca) > 1.0d-14) then
        vxu = bxcor/alphfca 
        vyu = bycor/alphfca
        vzu = bzcor/alphfca
      else
        emdgca=0.0d0
        vxu=0.0d0; vyu=0.0d0; vzu=0.0d0
      end if



      call peos_q2hprho_NS(emdca, hca, preca, rhoca, eneca)
      call peos_q2hprho_disk(emdgca, hdca, predca, rhogca, enedca)

      write(file_unit, '(1p,5E25.15)') xcac, ycac, zcac, rhoca, rhogca
    end do
  end do
end do
!rhogca is disk density

close(file_unit)



write(*,*) 'Data written to ', filename

write(6,'(a16)') "Deallocating...."

! --- Neutron-star fluid arrays ---
deallocate( emd, omef, rs )

! --- BH/disk arrays ---
deallocate( emdg, omeg )





end program coc2cac
