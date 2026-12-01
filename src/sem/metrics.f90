! Copyright (c) 2026, The Neko Authors
! All rights reserved.
!
! Redistribution and use in source and binary forms, with or without
! modification, are permitted provided that the following conditions
! are met:
!
!   * Redistributions of source code must retain the above copyright
!     notice, this list of conditions and the following disclaimer.
!
!   * Redistributions in binary form must reproduce the above
!     copyright notice, this list of conditions and the following
!     disclaimer in the documentation and/or other materials provided
!     with the distribution.
!
!   * Neither the name of the authors nor the names of its
!     contributors may be used to endorse or promote products derived
!     from this software without specific prior written permission.
!
! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
! POSSIBILITY OF SUCH DAMAGE.
!
!> Implements `metrics_t`.
module metrics
  use device, only : device_map, device_unmap, device_memcpy, DEVICE_TO_HOST
  use device_coef, only : device_coef_generate_dxydrst
  use dofmap, only : dofmap_t
  use math, only : rzero, rone, copy, chsign, addcol3, subcol3, invers2
  use mesh, only : mesh_t
  use mxm_wrapper, only : mxm
  use neko_config, only : NEKO_BCKND_DEVICE
  use num_types, only : rp
  use space, only : space_t
  use utils, only : neko_error
  use, intrinsic :: iso_c_binding, only : c_ptr, C_NULL_PTR
  implicit none
  private

  !> Derivatives of the mapping between the reference element, with
  !! coordinates \f$ (r, s, t) \f$, and the physical element, with
  !! coordinates \f$ (x, y, z) \f$, at the nodes of a function space.
  !! Arrays use indices (i,j,k,e): element e, local coordinate (i,j,k).
  type, public :: metrics_t
     !> Derivatives of the physical coordinates,
     !! \f$ dx/dr, dy/dr, dz/dr \f$,
     !! \f$ dx/ds, dy/ds, dz/ds \f$,
     !! \f$ dx/dt, dy/dt, dz/dt \f$.
     real(kind=rp), allocatable :: dxdr(:,:,:,:), dydr(:,:,:,:), dzdr(:,:,:,:)
     real(kind=rp), allocatable :: dxds(:,:,:,:), dyds(:,:,:,:), dzds(:,:,:,:)
     real(kind=rp), allocatable :: dxdt(:,:,:,:), dydt(:,:,:,:), dzdt(:,:,:,:)
     !> Derivatives of the reference coordinates, multiplied by the
     !! Jacobian `jac`,
     !! \f$ J dr/dx, J dr/dy, J dr/dz \f$,
     !! \f$ J ds/dx, J ds/dy, J ds/dz \f$,
     !! \f$ J dt/dx, J dt/dy, J dt/dz \f$.
     real(kind=rp), allocatable :: drdx(:,:,:,:), drdy(:,:,:,:), drdz(:,:,:,:)
     real(kind=rp), allocatable :: dsdx(:,:,:,:), dsdy(:,:,:,:), dsdz(:,:,:,:)
     real(kind=rp), allocatable :: dtdx(:,:,:,:), dtdy(:,:,:,:), dtdz(:,:,:,:)
     !> Jacobian, the determinant of the matrix of `dxdr` to `dzdt`.
     real(kind=rp), allocatable :: jac(:,:,:,:)
     !> Inverse of the Jacobian.
     real(kind=rp), allocatable :: jacinv(:,:,:,:)

     !> The function space.
     type(space_t), pointer :: Xh => null()
     !> The mesh.
     type(mesh_t), pointer :: msh => null()
     !> The dofmap whose coordinates the mapping is computed from.
     type(dofmap_t), pointer :: dof => null()

     !
     ! Device pointers (if present)
     !

     type(c_ptr) :: dxdr_d = C_NULL_PTR
     type(c_ptr) :: dydr_d = C_NULL_PTR
     type(c_ptr) :: dzdr_d = C_NULL_PTR
     type(c_ptr) :: dxds_d = C_NULL_PTR
     type(c_ptr) :: dyds_d = C_NULL_PTR
     type(c_ptr) :: dzds_d = C_NULL_PTR
     type(c_ptr) :: dxdt_d = C_NULL_PTR
     type(c_ptr) :: dydt_d = C_NULL_PTR
     type(c_ptr) :: dzdt_d = C_NULL_PTR
     type(c_ptr) :: drdx_d = C_NULL_PTR
     type(c_ptr) :: drdy_d = C_NULL_PTR
     type(c_ptr) :: drdz_d = C_NULL_PTR
     type(c_ptr) :: dsdx_d = C_NULL_PTR
     type(c_ptr) :: dsdy_d = C_NULL_PTR
     type(c_ptr) :: dsdz_d = C_NULL_PTR
     type(c_ptr) :: dtdx_d = C_NULL_PTR
     type(c_ptr) :: dtdy_d = C_NULL_PTR
     type(c_ptr) :: dtdz_d = C_NULL_PTR
     type(c_ptr) :: jac_d = C_NULL_PTR
     type(c_ptr) :: jacinv_d = C_NULL_PTR
   contains
     !> Constructor from the coordinates of a dofmap.
     procedure, private, pass(this) :: init_from_dof => metrics_init_from_dof
     !> Constructor that allocates `drdx` to `dtdz` only.
     procedure, private, pass(this) :: init_inverse => metrics_init_inverse
     generic :: init => init_from_dof, init_inverse
     !> Destructor.
     procedure, pass(this) :: free => metrics_free
     !> Recompute from the current coordinates of the dofmap.
     procedure, pass(this) :: update => metrics_update
  end type metrics_t

contains

  !> Constructor from the coordinates of a dofmap.
  !! @details Allocates and computes all the members.
  !! @param dof The dofmap.
  subroutine metrics_init_from_dof(this, dof)
    class(metrics_t), intent(inout) :: this
    type(dofmap_t), intent(in), target :: dof
    type(space_t), pointer :: Xh
    type(mesh_t), pointer :: msh
    integer :: n

    call this%free()

    this%dof => dof
    this%Xh => dof%Xh
    this%msh => dof%msh
    Xh => this%Xh
    msh => this%msh

    allocate(this%dxdr(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dydr(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dzdr(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dxds(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dyds(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dzds(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dxdt(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dydt(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dzdt(Xh%lx, Xh%ly, Xh%lz, msh%nelv))

    allocate(this%drdx(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%drdy(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%drdz(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dsdx(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dsdy(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dsdz(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dtdx(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dtdy(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dtdz(Xh%lx, Xh%ly, Xh%lz, msh%nelv))

    allocate(this%jac(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%jacinv(Xh%lx, Xh%ly, Xh%lz, msh%nelv))

    if (NEKO_BCKND_DEVICE .eq. 1) then
       n = Xh%lx * Xh%ly * Xh%lz * msh%nelv
       call device_map(this%dxdr, this%dxdr_d, n)
       call device_map(this%dydr, this%dydr_d, n)
       call device_map(this%dzdr, this%dzdr_d, n)
       call device_map(this%dxds, this%dxds_d, n)
       call device_map(this%dyds, this%dyds_d, n)
       call device_map(this%dzds, this%dzds_d, n)
       call device_map(this%dxdt, this%dxdt_d, n)
       call device_map(this%dydt, this%dydt_d, n)
       call device_map(this%dzdt, this%dzdt_d, n)

       call device_map(this%drdx, this%drdx_d, n)
       call device_map(this%drdy, this%drdy_d, n)
       call device_map(this%drdz, this%drdz_d, n)
       call device_map(this%dsdx, this%dsdx_d, n)
       call device_map(this%dsdy, this%dsdy_d, n)
       call device_map(this%dsdz, this%dsdz_d, n)
       call device_map(this%dtdx, this%dtdx_d, n)
       call device_map(this%dtdy, this%dtdy_d, n)
       call device_map(this%dtdz, this%dtdz_d, n)

       call device_map(this%jac, this%jac_d, n)
       call device_map(this%jacinv, this%jacinv_d, n)
    end if

    call metrics_compute(this, to_host = .true.)

  end subroutine metrics_init_from_dof

  !> Constructor that allocates `drdx` to `dtdz` only.
  !! @details The values are not set; the caller fills them, for example
  !! by interpolation from another space. `update` cannot be used.
  !! @param Xh The function space.
  !! @param msh The mesh.
  subroutine metrics_init_inverse(this, Xh, msh)
    class(metrics_t), intent(inout) :: this
    type(space_t), intent(in), target :: Xh
    type(mesh_t), intent(in), target :: msh
    integer :: n

    call this%free()

    this%Xh => Xh
    this%msh => msh

    allocate(this%drdx(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%drdy(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%drdz(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dsdx(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dsdy(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dsdz(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dtdx(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dtdy(Xh%lx, Xh%ly, Xh%lz, msh%nelv))
    allocate(this%dtdz(Xh%lx, Xh%ly, Xh%lz, msh%nelv))

    if (NEKO_BCKND_DEVICE .eq. 1) then
       n = Xh%lx * Xh%ly * Xh%lz * msh%nelv
       call device_map(this%drdx, this%drdx_d, n)
       call device_map(this%drdy, this%drdy_d, n)
       call device_map(this%drdz, this%drdz_d, n)
       call device_map(this%dsdx, this%dsdx_d, n)
       call device_map(this%dsdy, this%dsdy_d, n)
       call device_map(this%dsdz, this%dsdz_d, n)
       call device_map(this%dtdx, this%dtdx_d, n)
       call device_map(this%dtdy, this%dtdy_d, n)
       call device_map(this%dtdz, this%dtdz_d, n)
    end if

  end subroutine metrics_init_inverse

  !> Destructor.
  subroutine metrics_free(this)
    class(metrics_t), intent(inout) :: this

    if (allocated(this%dxdr)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dxdr, this%dxdr_d)
       end if
       deallocate(this%dxdr)
    end if
    if (allocated(this%dydr)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dydr, this%dydr_d)
       end if
       deallocate(this%dydr)
    end if
    if (allocated(this%dzdr)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dzdr, this%dzdr_d)
       end if
       deallocate(this%dzdr)
    end if
    if (allocated(this%dxds)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dxds, this%dxds_d)
       end if
       deallocate(this%dxds)
    end if
    if (allocated(this%dyds)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dyds, this%dyds_d)
       end if
       deallocate(this%dyds)
    end if
    if (allocated(this%dzds)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dzds, this%dzds_d)
       end if
       deallocate(this%dzds)
    end if
    if (allocated(this%dxdt)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dxdt, this%dxdt_d)
       end if
       deallocate(this%dxdt)
    end if
    if (allocated(this%dydt)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dydt, this%dydt_d)
       end if
       deallocate(this%dydt)
    end if
    if (allocated(this%dzdt)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dzdt, this%dzdt_d)
       end if
       deallocate(this%dzdt)
    end if

    if (allocated(this%drdx)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%drdx, this%drdx_d)
       end if
       deallocate(this%drdx)
    end if
    if (allocated(this%drdy)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%drdy, this%drdy_d)
       end if
       deallocate(this%drdy)
    end if
    if (allocated(this%drdz)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%drdz, this%drdz_d)
       end if
       deallocate(this%drdz)
    end if
    if (allocated(this%dsdx)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dsdx, this%dsdx_d)
       end if
       deallocate(this%dsdx)
    end if
    if (allocated(this%dsdy)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dsdy, this%dsdy_d)
       end if
       deallocate(this%dsdy)
    end if
    if (allocated(this%dsdz)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dsdz, this%dsdz_d)
       end if
       deallocate(this%dsdz)
    end if
    if (allocated(this%dtdx)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dtdx, this%dtdx_d)
       end if
       deallocate(this%dtdx)
    end if
    if (allocated(this%dtdy)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dtdy, this%dtdy_d)
       end if
       deallocate(this%dtdy)
    end if
    if (allocated(this%dtdz)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%dtdz, this%dtdz_d)
       end if
       deallocate(this%dtdz)
    end if

    if (allocated(this%jac)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%jac, this%jac_d)
       end if
       deallocate(this%jac)
    end if
    if (allocated(this%jacinv)) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_unmap(this%jacinv, this%jacinv_d)
       end if
       deallocate(this%jacinv)
    end if

    nullify(this%Xh)
    nullify(this%msh)
    nullify(this%dof)

  end subroutine metrics_free

  !> Recompute from the current coordinates of the dofmap.
  !! @details On a device backend, the host arrays are not updated.
  subroutine metrics_update(this)
    class(metrics_t), intent(inout) :: this

    if (.not. associated(this%dof)) then
       call neko_error('The metrics were not created from a dofmap')
    end if

    call metrics_compute(this, to_host = .false.)

  end subroutine metrics_update

  !> Compute all the members from the coordinates of the dofmap.
  !! @param to_host Whether to copy the result to the host arrays on a
  !! device backend.
  subroutine metrics_compute(this, to_host)
    type(metrics_t), intent(inout) :: this
    logical, intent(in) :: to_host
    integer :: e, i, lxy, lyz, ntot

    lxy = this%Xh%lx*this%Xh%ly
    lyz = this%Xh%ly*this%Xh%lz
    ntot = this%dof%size()

    associate(drdx => this%drdx, drdy => this%drdy, drdz => this%drdz, &
         dsdx => this%dsdx, dsdy => this%dsdy, dsdz => this%dsdz, &
         dtdx => this%dtdx, dtdy => this%dtdy, dtdz => this%dtdz, &
         dxdr => this%dxdr, dydr => this%dydr, dzdr => this%dzdr, &
         dxds => this%dxds, dyds => this%dyds, dzds => this%dzds, &
         dxdt => this%dxdt, dydt => this%dydt, dzdt => this%dzdt, &
         dx => this%Xh%dx, dy => this%Xh%dy, dz => this%Xh%dz, &
         x => this%dof%x%x, y => this%dof%y%x, z => this%dof%z%x, &
         lx => this%Xh%lx, ly => this%Xh%ly, lz => this%Xh%lz, &
         dyt => this%Xh%dyt, dzt => this%Xh%dzt, &
         jacinv => this%jacinv, jac => this%jac)

      if (NEKO_BCKND_DEVICE .eq. 1) then

         call device_coef_generate_dxydrst( &
              this%drdx_d, this%drdy_d, this%drdz_d, &
              this%dsdx_d, this%dsdy_d, this%dsdz_d, &
              this%dtdx_d, this%dtdy_d, this%dtdz_d, &
              this%dxdr_d, this%dydr_d, this%dzdr_d, &
              this%dxds_d, this%dyds_d, this%dzds_d, &
              this%dxdt_d, this%dydt_d, this%dzdt_d, &
              this%Xh%dx_d, this%Xh%dy_d, this%Xh%dz_d, &
              this%dof%x%x_d, this%dof%y%x_d, this%dof%z%x_d, &
              this%jacinv_d, this%jac_d, this%Xh%lx, this%msh%nelv)

         ! copy to host only at initialization.
         if (to_host) then
            call device_memcpy(dxdr, this%dxdr_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dydr, this%dydr_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dzdr, this%dzdr_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dxds, this%dxds_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dyds, this%dyds_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dzds, this%dzds_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dxdt, this%dxdt_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dydt, this%dydt_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dzdt, this%dzdt_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(drdx, this%drdx_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(drdy, this%drdy_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(drdz, this%drdz_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dsdx, this%dsdx_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dsdy, this%dsdy_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dsdz, this%dsdz_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dtdx, this%dtdx_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dtdy, this%dtdy_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(dtdz, this%dtdz_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(jac, this%jac_d, ntot, DEVICE_TO_HOST, &
                 sync = .false.)
            call device_memcpy(jacinv, this%jacinv_d, ntot, DEVICE_TO_HOST, &
                 sync = .true.)
         end if

      else
         !$omp parallel do private(i)
         do e = 1, this%msh%nelv
            call mxm(dx, lx, x(1,1,1,e), lx, dxdr(1,1,1,e), lyz)
            call mxm(dx, lx, y(1,1,1,e), lx, dydr(1,1,1,e), lyz)
            call mxm(dx, lx, z(1,1,1,e), lx, dzdr(1,1,1,e), lyz)

            do i = 1, lz
               call mxm(x(1,1,i,e), lx, dyt, ly, dxds(1,1,i,e), ly)
               call mxm(y(1,1,i,e), lx, dyt, ly, dyds(1,1,i,e), ly)
               call mxm(z(1,1,i,e), lx, dyt, ly, dzds(1,1,i,e), ly)
            end do

            ! In 2D, x and y do not depend on t, and dz/dt = 1.
            if (this%msh%gdim .eq. 3) then
               call mxm(x(1,1,1,e), lxy, dzt, lz, dxdt(1,1,1,e), lz)
               call mxm(y(1,1,1,e), lxy, dzt, lz, dydt(1,1,1,e), lz)
               call mxm(z(1,1,1,e), lxy, dzt, lz, dzdt(1,1,1,e), lz)
            else
               call rzero(dxdt(1,1,1,e), lxy)
               call rzero(dydt(1,1,1,e), lxy)
               call rone(dzdt(1,1,1,e), lxy)
            end if
         end do
         !$omp end parallel do

         if (this%msh%gdim .eq. 2) then
            call rzero (jac, ntot)
            call addcol3 (jac, dxdr, dyds, ntot)
            call subcol3 (jac, dxds, dydr, ntot)
            call copy (drdx, dyds, ntot)
            call copy (drdy, dxds, ntot)
            call chsign (drdy, ntot)
            call copy (dsdx, dydr, ntot)
            call chsign (dsdx, ntot)
            call copy (dsdy, dxdr, ntot)
            call rzero (drdz, ntot)
            call rzero (dsdz, ntot)
            call rone (dtdz, ntot)
         else
            !$omp parallel private(i)
            !$omp do simd
            do i = 1, ntot
               jac(i, 1, 1, 1) = 0.0_rp
            end do
            !$omp end do simd
            !$omp do simd
            do i = 1, ntot
               jac(i, 1, 1, 1) = jac(i, 1, 1, 1) + ( dxdr(i, 1, 1, 1) &
                    * dyds(i, 1, 1, 1) * dzdt(i, 1, 1, 1) )

               jac(i, 1, 1, 1) = jac(i, 1, 1, 1) + ( dxdt(i, 1, 1, 1) &
                    * dydr(i, 1, 1, 1) * dzds(i, 1, 1, 1) )

               jac(i, 1, 1, 1) = jac(i, 1, 1, 1) + ( dxds(i, 1, 1, 1) &
                    * dydt(i, 1, 1, 1) * dzdr(i, 1, 1, 1) )
            end do
            !$omp end do simd
            !$omp do simd
            do i = 1, ntot
               jac(i, 1, 1, 1) = jac(i, 1, 1, 1) - ( dxdr(i, 1, 1, 1) &
                    * dydt(i, 1, 1, 1) * dzds(i, 1, 1, 1) )

               jac(i, 1, 1, 1) = jac(i, 1, 1, 1) - ( dxds(i, 1, 1, 1) &
                    * dydr(i, 1, 1, 1) * dzdt(i, 1, 1, 1) )

               jac(i, 1, 1, 1) = jac(i, 1, 1, 1) - ( dxdt(i, 1, 1, 1) &
                    * dyds(i, 1, 1, 1) * dzdr(i, 1, 1, 1) )
            end do
            !$omp end do simd
            !$omp do simd
            do i = 1, ntot
               drdx(i, 1, 1, 1) = dyds(i, 1, 1, 1) * dzdt(i, 1, 1, 1) &
                    - dydt(i, 1, 1, 1) * dzds(i, 1, 1, 1)

               drdy(i, 1, 1, 1) = dxdt(i, 1, 1, 1) * dzds(i, 1, 1, 1) &
                    - dxds(i, 1, 1, 1) * dzdt(i, 1, 1, 1)

               drdz(i, 1, 1, 1) = dxds(i, 1, 1, 1) * dydt(i, 1, 1, 1) &
                    - dxdt(i, 1, 1, 1) * dyds(i, 1, 1, 1)
            end do
            !$omp end do simd
            !$omp do simd
            do i = 1, ntot
               dsdx(i, 1, 1, 1) = dydt(i, 1, 1, 1) * dzdr(i, 1, 1, 1) &
                    - dydr(i, 1, 1, 1) * dzdt(i, 1, 1, 1)

               dsdy(i, 1, 1, 1) = dxdr(i, 1, 1, 1) * dzdt(i, 1, 1, 1) &
                    - dxdt(i, 1, 1, 1) * dzdr(i, 1, 1, 1)

               dsdz(i, 1, 1, 1) = dxdt(i, 1, 1, 1) * dydr(i, 1, 1, 1) &
                    - dxdr(i, 1, 1, 1) * dydt(i, 1, 1, 1)
            end do
            !$omp end do simd
            !$omp do simd
            do i = 1, ntot
               dtdx(i, 1, 1, 1) = dydr(i, 1, 1, 1) * dzds(i, 1, 1, 1) &
                    - dyds(i, 1, 1, 1) * dzdr(i, 1, 1, 1)

               dtdy(i, 1, 1, 1) = dxds(i, 1, 1, 1) * dzdr(i, 1, 1, 1) &
                    - dxdr(i, 1, 1, 1) * dzds(i, 1, 1, 1)

               dtdz(i, 1, 1, 1) = dxdr(i, 1, 1, 1) * dyds(i, 1, 1, 1) &
                    - dxds(i, 1, 1, 1) * dydr(i, 1, 1, 1)
            end do
            !$omp end do simd
            !$omp end parallel
         end if
         call invers2(jacinv, jac, ntot)
      end if
    end associate


  end subroutine metrics_compute

end module metrics
