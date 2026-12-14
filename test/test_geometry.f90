! This file is part of mctc-lib.
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.

!> Tests for Cartesian molecular geometry
module test_geometry
   use mctc_data, only : get_atomic_mass
   use mctc_env, only : wp
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, check
   use mctc_geometry, only : get_center_of_mass, get_center_of_geometry, &
      & get_inertia_tensor, get_principal_moments, get_principal_axes, &
      & get_radius_of_gyration, translate, rotate, align_to_principal_axes, &
      & is_linear, is_planar, get_bounding_box, get_extent, get_distance, &
      & get_displacement, get_distance_matrix
   use mctc_io, only : structure_type, new
   use mctc_io_math, only : matdet_3x3
   implicit none
   private

   public :: collect_geometry

   real(wp), parameter :: thr = 1.0e-12_wp
   real(wp), parameter :: rotation(3, 3) = reshape([ &
      & 1.0_wp, 2.0_wp, 2.0_wp, 2.0_wp, 1.0_wp, -2.0_wp, &
      & -2.0_wp, 2.0_wp, -1.0_wp], [3, 3]) / 3.0_wp
   real(wp), parameter :: origin(3) = [-4.0_wp, 2.0_wp, 7.0_wp]


contains


!> Collect molecular geometry tests
subroutine collect_geometry(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("isotope-masses", test_masses), &
      & new_unittest("principal-frame", test_axes), &
      & new_unittest("degenerate-moments", test_degenerate), &
      & new_unittest("nearly-degenerate", test_narrow), &
      & new_unittest("shape", test_shape), &
      & new_unittest("rigid-transforms", test_transform), &
      & new_unittest("distances", test_distances), &
      & new_unittest("empty-and-single", test_small) &
      & ]

end subroutine collect_geometry


!> Check isotope lookup, unequal masses and a per-atom override.
subroutine test_masses(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp) :: xyz(3, 3), mass(3), center(3), radius

   xyz = 0.0_wp
   xyz(1, :) = [-2.0_wp, 1.0_wp, 4.0_wp]
   call new(mol, ["H", "D", "T"], xyz)
   mass = get_atomic_mass(["H", "D", "T"])
   center = matmul(xyz, mass) / sum(mass)
   radius = sqrt(sum(mass * (xyz(1, :) - center(1))**2) / sum(mass))
   call check(error, maxval(abs(get_center_of_mass(mol) - center)) < thr)
   if (allocated(error)) return

   call check(error, get_radius_of_gyration(mol), radius, thr=thr)
   if (allocated(error)) return

   mass = [1.0_wp, 0.0_wp, 1.0_wp]
   call check(error, get_radius_of_gyration(mol, mass), 3.0_wp, thr=thr)
   if (allocated(error)) return

   mass = 0.0_wp
   call check(error, maxval(abs(get_center_of_mass(mol, mass))) < thr)
   if (allocated(error)) return

   call check(error, get_radius_of_gyration(mol, mass), 0.0_wp, thr=thr)

end subroutine test_masses


!> A triangle with known tensor, rotated away from the Cartesian axes
subroutine test_axes(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp), parameter :: mass(3) = [1.0_wp, 1.0_wp, 2.0_wp]
   real(wp) :: xyz(3, 3), axes(3, 3), moments(3), tensor(3, 3), ref(3, 3)
   real(wp) :: center(3), distances(3, 3), aligned(3, 3)

   xyz = 0.0_wp
   xyz(1, :) = [-1.0_wp, 1.0_wp, 0.0_wp]
   xyz(2, :) = [-1.0_wp, -1.0_wp, 1.0_wp]
   call new(mol, [6, 6, 6], matmul(rotation, xyz))
   call translate(mol, origin)
   call get_distance_matrix(mol, distances)
   call get_principal_axes(mol, axes, moments, mass, center)
   call check(error, maxval(abs(center - origin)) < thr)
   if (allocated(error)) return

   call check(error, matdet_3x3(axes), 1.0_wp, thr=thr)
   if (allocated(error)) return

   call check(error, maxval(abs(moments - [2.0_wp, 4.0_wp, 6.0_wp])) < thr)
   if (allocated(error)) return

   ref = 0.0_wp
   ref(1, 1) = 2.0_wp
   ref(2, 2) = 4.0_wp
   ref(3, 3) = 6.0_wp
   tensor = get_inertia_tensor(mol, mass)
   call check(error, maxval(abs(matmul(transpose(axes), matmul(tensor, axes)) &
      & - ref)) < thr)
   if (allocated(error)) return

   call align_to_principal_axes(mol, mass)
   call check(error, maxval(abs(get_center_of_mass(mol, mass))) < thr)
   if (allocated(error)) return

   call check(error, maxval(abs(get_inertia_tensor(mol, mass) - ref)) < thr)
   if (allocated(error)) return

   call get_distance_matrix(mol, aligned)
   call check(error, maxval(abs(distances - aligned)) < thr)

end subroutine test_axes


!> Linear molecules and spherical tops have non-unique principal axes.
subroutine test_degenerate(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp) :: xyz(3, 4), moments(3), axes(3, 3), mass

   xyz = 0.0_wp
   xyz(1, :) = [-2.0_wp, -1.0_wp, 1.0_wp, 2.0_wp]
   call new(mol, [6, 6, 6, 6], matmul(rotation, xyz))
   mass = get_atomic_mass(6)
   moments = get_principal_moments(mol) / mass
   call check(error, maxval(abs(moments - [0.0_wp, 10.0_wp, 10.0_wp])) < thr)
   if (allocated(error)) return

   call align_to_principal_axes(mol)
   call check(error, maxval(abs(mol%xyz(2:3, :))) < thr)
   if (allocated(error)) return

   mol%xyz(1, :) = [1.0_wp, 1.0_wp, -1.0_wp, -1.0_wp]
   mol%xyz(2, :) = [1.0_wp, -1.0_wp, 1.0_wp, -1.0_wp]
   mol%xyz(3, :) = [1.0_wp, -1.0_wp, -1.0_wp, 1.0_wp]
   call get_principal_axes(mol, axes, moments)
   call check(error, maxval(abs(moments / mass - 8.0_wp)) < thr)
   if (allocated(error)) return

   call check(error, matdet_3x3(axes), 1.0_wp, thr=thr)

end subroutine test_degenerate


!> The two large moments of a narrow planar cross differ by only 2e-10.
subroutine test_narrow(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp) :: xyz(3, 4), moments(3), axes(3, 3), mass(4)

   mass = 1.0_wp
   xyz(:, 1) = rotation(:, 1)
   xyz(:, 2) = -xyz(:, 1)
   xyz(:, 3) = 1.0e-5_wp * rotation(:, 2)
   xyz(:, 4) = -xyz(:, 3)
   call new(mol, [1, 1, 1, 1], xyz)
   call check(error, is_planar(mol) .and. .not.is_linear(mol))
   if (allocated(error)) return

   call get_principal_axes(mol, axes, moments, mass)
   call check(error, moments(3) - moments(2), 2.0e-10_wp, thr=thr)
   if (allocated(error)) return

   call check(error, maxval(abs(matmul(axes(:, 3), xyz))) < 1.0e-9_wp)

end subroutine test_narrow


!> Test RMS thresholds, including rotated and translated structures.
subroutine test_shape(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp) :: xyz(3, 4)

   xyz = 0.0_wp
   xyz(1, :) = [-1.0_wp, 1.0_wp, -1.0_wp, 1.0_wp]
   call new(mol, [1, 6, 7, 8], matmul(rotation, xyz))
   call translate(mol, origin)
   call check(error, is_linear(mol) .and. is_planar(mol))
   if (allocated(error)) return

   xyz(2, :) = [-0.5_wp, -0.5_wp, 0.5_wp, 0.5_wp]
   mol%xyz = matmul(rotation, xyz)
   call check(error, .not.is_linear(mol) .and. is_planar(mol))
   if (allocated(error)) return

   call check(error, is_linear(mol, tol=0.51_wp))
   if (allocated(error)) return

   xyz(3, :) = [0.01_wp, -0.01_wp, -0.01_wp, 0.01_wp]
   mol%xyz = matmul(rotation, xyz)
   call translate(mol, origin)
   call check(error, .not.is_planar(mol, tol=0.009_wp))
   if (allocated(error)) return

   call check(error, is_planar(mol, tol=0.011_wp))

end subroutine test_shape


!> Check active rotations around a pivot and bounds after translation.
subroutine test_transform(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp) :: xyz(3, 2), lower(3), upper(3), center(3)

   xyz = 0.0_wp
   xyz(1, 2) = 3.0_wp
   call new(mol, [1, 8], xyz, lattice=rotation)
   call translate(mol, origin)
   call rotate(mol, rotation, origin)
   call get_bounding_box(mol, lower, upper)
   call check(error, maxval(abs(lower - origin)) < thr)
   if (allocated(error)) return

   call check(error, maxval(abs(upper - origin - 3.0_wp * rotation(:, 1))) < thr)
   if (allocated(error)) return

   center = get_center_of_geometry(mol)
   call check(error, maxval(abs(center - 0.5_wp * (lower + upper))) < thr)
   if (allocated(error)) return

   call check(error, maxval(abs(get_extent(mol) - [1.0_wp, 2.0_wp, 2.0_wp])) < thr)
   if (allocated(error)) return

   call check(error, maxval(abs(mol%lattice - rotation)) < thr)
   if (allocated(error)) return

   call check(error, get_distance(mol, 1, 2), 3.0_wp, thr=thr)

end subroutine test_transform


!> Exercise both triangles of the distance matrix with a known spacing.
subroutine test_distances(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 300
   type(structure_type) :: mol
   real(wp), allocatable :: distances(:, :)
   real(wp) :: xyz(3, nat), step(3)
   integer :: iat, jat, numbers(nat)

   numbers = 6
   step = [-3.0_wp, 4.0_wp, 0.0_wp]
   do iat = 1, nat
      xyz(:, iat) = iat * step
   end do
   call new(mol, numbers, xyz)
   call check(error, maxval(abs(get_displacement(mol, 2, 1) - step)) < thr)
   if (allocated(error)) return

   allocate(distances(nat, nat))
   call get_distance_matrix(mol, distances)
   do iat = 1, nat
      do jat = 1, nat
         call check(error, distances(jat, iat), 5.0_wp * abs(jat - iat), thr=thr)
         if (allocated(error)) return
      end do
   end do

end subroutine test_distances


!> Empty structures and single atoms have no spatial extent.
subroutine test_small(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   real(wp) :: axes(3, 3), moments(3), distances(0, 0)

   call get_principal_axes(mol, axes, moments)
   call check(error, matdet_3x3(axes), 1.0_wp, thr=thr)
   if (allocated(error)) return

   call check(error, maxval(abs(moments)) < thr)
   if (allocated(error)) return

   call check(error, maxval(abs(get_center_of_geometry(mol))) < thr)
   if (allocated(error)) return

   call check(error, maxval(abs(get_extent(mol))) < thr)
   if (allocated(error)) return

   call get_distance_matrix(mol, distances)
   call new(mol, [8], reshape(origin, [3, 1]))
   call check(error, is_linear(mol) .and. is_planar(mol))
   if (allocated(error)) return

   call check(error, get_radius_of_gyration(mol), 0.0_wp, thr=thr)
   if (allocated(error)) return

   call align_to_principal_axes(mol)
   call check(error, maxval(abs(mol%xyz)) < thr)

end subroutine test_small


end module test_geometry
