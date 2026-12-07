target_sources(general_cc_lib PRIVATE orbit-string.cpp utils.cpp)
    
target_sources(general_cc PRIVATE general_cc.cpp integral_trans.cpp 
    t1_transform.cpp cc_energy.cpp contract.cpp contractions/Fab.cpp contractions/Fai.cpp
    contractions/Fia.cpp contractions/Fij.cpp contractions/Wabcd.cpp contractions/Wabic.cpp
    contractions/Wabij.cpp contractions/Wiajk.cpp contractions/Wiabc.cpp contractions/Wiajb.cpp
    contractions/Wijab.cpp contractions/Wijka.cpp contractions/Wijkl.cpp)