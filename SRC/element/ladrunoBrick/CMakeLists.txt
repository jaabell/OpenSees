# LadrunoBrick: unified 8-node hexahedral solid element (N. Mora-Bowen, Ladruno)
target_sources(OPS_Element
    PRIVATE
    LadrunoBrick.cpp
    OPS_LadrunoBrick.cpp
    PUBLIC
    LadrunoBrick.h
)

target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
