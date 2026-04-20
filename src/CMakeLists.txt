add_executable(case1 case1.cc)
add_executable(case2 case2.cc)
add_executable(case3 case3.cc)
add_executable(case4 case4.cc)

target_link_dune_default_libraries(case1)
target_link_dune_default_libraries(case2)
target_link_dune_default_libraries(case3)
target_link_dune_default_libraries(case4)

dune_symlink_to_source_files(FILES case1.ini
                                   case2.ini
                                   case3.ini
                                   case4.ini
                                   cylinder_with_hole_r1_ref0.msh
                                   cylinder_with_hole_r1_ref1.msh
                                   cylinder_with_hole_r1_ref2.msh
                                   cylinder_with_hole_r0_1_ref0.msh
                                   cylinder_with_hole_r0_1_ref1.msh
                                   cylinder_with_hole_r0_1_ref2.msh
                                   cylinder_full_r1.msh
                                   cylinder_full_r0_1.msh
                                   )
