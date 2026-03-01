"""Simulated annealing optimization for TC-based community structure."""
from __future__ import annotations 

import math 
import time 
import warnings 
from dataclasses import dataclass 
from pathlib import Path 
from typing import Optional 

import numpy as np 
from numpy .typing import ArrayLike 
from scipy .stats import spearmanr ,ConstantInputWarning 

from ..fcn .calc_calt_nint import calc_calt_nint 
from ..fcn .calc_o_logdet import calc_o_logdet 
from ..fcn .calc_i_alt import calc_i_alt 
from ..fcn .partition_distance import partition_distance 
from ..fcn .agreement import agreement 
from ..fcn .consensus import consensus_und 
from ..utils .io import load_mat ,save_mat ,ensure_dir 
from ..utils .rng import get_rng 


@dataclass 
class AnnealingConfig :
    """Configuration for annealing runs."""
    iter :int =100 # number of independent attempts
    riter :int =1_000_000 # iterations per attempt
    hfrac :float =10.0 # temperature decay fraction
    T0 :float =1.0 # initial temperature
    samp :int =100 # samples for O-info estimation
    seed :Optional [int ]=None # random seed

    @classmethod 
    def quick_test (cls )->'AnnealingConfig':
        """Quick configuration for smoke testing."""
        return cls (
        iter =5 ,# small number of attempts
        riter =1000 ,# few iterations per attempt
        samp =10 ,# fewer samples for speed
        )

    @property 
    def texp (self )->float :
        """Annealing temperature decay factor."""
        return 1.0 -self .hfrac /float (self .riter )


def _histcounts (partition :np .ndarray ,numclust :int )->np .ndarray :
    """Histogram counts of partition labels."""
    counts ,_ =np .histogram (partition ,bins =np .arange (0.5 ,numclust +1.5 ,1 ))
    return counts .astype (int )


def _module_tc (partition :np .ndarray ,matrix :np .ndarray ,Ilvl :np .ndarray ,numclust :int )->tuple [float ,np .ndarray ,np .ndarray ]:
    """Compute module cost and sizes for a partition."""
    mod_size =_histcounts (partition ,numclust )
    tc_mod =np .zeros (numclust ,dtype =float )

    # Compute TC per module.
    for idx in range (1 ,numclust +1 ):
        members =np .where (partition ==idx )[0 ]
        if members .size ==0 :
            continue 
        sub =matrix [np .ix_ (members ,members )]
        tc_mod [idx -1 ]=calc_i_alt (sub )

    # Evaluate cost against level curve.
    nonzero =mod_size >0 
    if not np .any (nonzero ):
        raise ValueError ("Degenerate partition: all communities are empty")

    base =Ilvl [mod_size [nonzero ]-1 ]
    cost =-float (np .mean (tc_mod [nonzero ]-base ))
    return cost ,tc_mod ,mod_size 


def _anneal_single (matrix :np .ndarray ,Ilvl :np .ndarray ,numclust :int ,cfg :AnnealingConfig ,rng :np .random .Generator )->tuple [np .ndarray ,float ]:
    """Run a single simulated annealing optimization."""
    n_nodes =matrix .shape [0 ]

    # Initialize a random partition.
    partition =rng .integers (1 ,numclust +1 ,size =n_nodes )
    cost ,_ ,_ =_module_tc (partition ,matrix ,Ilvl ,numclust )
    hicost =maxcost =cost 
    best_partition =partition .copy ()
    current_partition =partition .copy ()
    H =cfg .riter 
    texp =cfg .texp 

    # Main annealing loop.
    for step in range (1 ,H +1 ):
    # Temperature schedule.
        Tc =cfg .T0 *math .exp (step *math .log (texp ))if texp >0 else 0.0 

        # Mutate a single node.
        node =int (rng .integers (0 ,n_nodes ))
        trial =current_partition .copy ()
        current_label =trial [node ]

        # Choose a different community label.
        choices =[c for c in range (1 ,numclust +1 )if c !=current_label ]
        trial [node ]=choices [int (rng .integers (0 ,len (choices )))]

        # Evaluate candidate partition.
        cost_new ,_ ,_ =_module_tc (trial ,matrix ,Ilvl ,numclust )

        # Acceptance test (Metropolis criterion).
        accept =cost_new <hicost
        if not accept and Tc >0 :
            delta =cost_new -hicost 
            if delta <700 :
                accept =rng .random ()<math .exp (-delta /Tc )
            else :
                accept =False 

        if accept :
            current_partition =trial 
            hicost =cost_new 
            # Track the best solution so far.
            if hicost <maxcost :
                best_partition =current_partition .copy ()
                maxcost =hicost 

    return best_partition ,-maxcost 


def run_main_tcoptimization (
data_dir :Path ,
out_dir :Path ,
comm_dir :Path ,
cfg :AnnealingConfig ,
subset_threshold :int =10_000 ,
)->None :
    """Run the full optimization pipeline and save results."""
    data_dir =Path (data_dir )
    out_dir =ensure_dir (out_dir )
    comm_dir =ensure_dir (comm_dir )

    # Compute TSE curve and O/TC/D metrics.
    print ("Computing TSE curve...")
    data =load_mat (data_dir /'grandaverage_HCP.mat')
    yeo =load_mat (data_dir /'yeo7_200.mat')

    # Extract matrices and labels.
    FC =np .array (data ['FC'],dtype =float )
    N_val =data .get ('N',FC .shape [0 ])
    N =int (np .asarray (N_val ).reshape (-1 )[0 ])if np .asarray (N_val ).size else FC .shape [0 ]
    yeo7 =np .array (yeo ['yeo7'],dtype =int ).reshape (-1 )

    # Deterministic RNG for reproducibility.
    rng =get_rng (cfg .seed )

    # Shuffle node order for robustness.
    randorder =rng .permutation (N )
    FCr =FC [np .ix_ (randorder ,randorder )]
    yeo7r =yeo7 [randorder ]

    # Compute TSE curve and O/TC/D metrics.
    print ("Computing TSE curve...")
    cn ,Ilvl ,Ilvl_max =calc_calt_nint (FC ,subset_threshold ,rng =rng )
    O ,TC ,D =calc_o_logdet (FC )

    # Save TSE curve to disk.
    save_mat (
    out_dir /'TSE_HCP_curve.mat',
    {
    'C':cn ,
    'Ilvl':Ilvl ,
    'Ilvl_max':Ilvl_max ,
    'O':O ,
    'TC':TC ,
    'D':D ,
    },
    )
    print ("Saved TSE curve")

    numclust_values =list (range (2 ,13 ))
    max_clusters =max (numclust_values )
    C_out_all =np .zeros ((N ,cfg .iter ,max_clusters +1 ),dtype =int )
    cost_out_all =np .zeros ((cfg .iter ,max_clusters +1 ),dtype =float )
    Obc_all =np .zeros ((cfg .iter ,max_clusters +1 ),dtype =float )
    Ibc_all =np .zeros ((cfg .iter ,max_clusters +1 ),dtype =float )
    Dbc_all =np .zeros ((cfg .iter ,max_clusters +1 ),dtype =float )
    Ibc2_all =np .zeros ((cfg .iter ,max_clusters +1 ),dtype =float )
    comm_sim =np .zeros (max_clusters +1 ,dtype =float )
    sim2yeo =np .zeros (max_clusters +1 ,dtype =float )
    sim2yeo_max =np .zeros (max_clusters +1 ,dtype =float )
    TCO_rat =np .zeros (max_clusters +1 ,dtype =float )
    TCI_rat =np .zeros (max_clusters +1 ,dtype =float )
    cc =np .zeros (max_clusters +1 ,dtype =float )
    ciu =np .zeros ((N ,max_clusters +1 ),dtype =int )

    start =time .perf_counter ()
    print (f"Testing {len (numclust_values )} community counts: {numclust_values }")

    for numclust in numclust_values :
        print (f"Optimizing numclust={numclust }")
        partitions =np .zeros ((N ,cfg .iter ),dtype =int )
        costs =np .zeros (cfg .iter ,dtype =float )
        for it in range (cfg .iter ):
            if it %10 ==0 or it ==cfg .iter -1 :
                print (f"  Sampling {it +1 }/{cfg .iter }")
            best_partition ,best_cost =_anneal_single (FCr ,Ilvl ,numclust ,cfg ,rng )
            partitions [:,it ]=best_partition 
            costs [it ]=best_cost 

        max_idx =int (np .argmax (costs ))
        max_value =float (costs [max_idx ])

        if cfg .iter >1 :
            vi ,mi =partition_distance (partitions )
            utri =np .triu (np .ones ((cfg .iter ,cfg .iter ),dtype =bool ),1 )
            comm_sim [numclust ]=float (mi [utri ].mean ())

        _ ,mi_to_yeo =partition_distance (partitions ,yeo7r )
        sim2yeo [numclust ]=float (mi_to_yeo .mean ())
        sim2yeo_max [numclust ]=float (mi_to_yeo [max_idx ])

        samp =cfg .samp 
        Obc =np .zeros (cfg .iter ,dtype =float )
        Ibc =np .zeros (cfg .iter ,dtype =float )
        Dbc =np .zeros (cfg .iter ,dtype =float )
        for it in range (cfg .iter ):
            if it %20 ==0 or it ==cfg .iter -1 :
                print (f"  Sampling {it +1 }/{cfg .iter }")
            ci =partitions [:,it ]
            stats =np .zeros ((samp ,3 ),dtype =float )
            for s in range (samp ):
                nod =[]
                for nc in range (1 ,numclust +1 ):
                    members =np .where (ci ==nc )[0 ]
                    if members .size ==0 :
                        raise ValueError ("Encountered empty community during sampling")
                    idx =members [int (rng .integers (0 ,members .size ))]
                    nod .append (idx )
                nod =np .array (nod ,dtype =int )
                stats [s ]=calc_o_logdet (FCr [np .ix_ (nod ,nod )])
            Obc [it ]=stats [:,0 ].mean ()
            Ibc [it ]=stats [:,1 ].mean ()
            Dbc [it ]=stats [:,2 ].mean ()

        with warnings .catch_warnings ():
            warnings .simplefilter ("ignore",ConstantInputWarning )
            rho ,_ =spearmanr (costs ,Obc )
        cc [numclust ]=float (rho )

        C_out_all [:,:,numclust ]=partitions 
        cost_out_all [:,numclust ]=costs 
        Obc_all [:,numclust ]=Obc 
        Ibc_all [:,numclust ]=Ibc 
        Dbc_all [:,numclust ]=Dbc 
        Ibc2_all [:,numclust ]=Ibc -Ilvl [numclust -1 ]

        denom_obc =Obc_all [max_idx ,numclust ]
        denom_ibc =Ibc_all [max_idx ,numclust ]
        TCO_rat [numclust ]=max_value /denom_obc if denom_obc !=0 else float ('inf')
        TCI_rat [numclust ]=max_value /denom_ibc if denom_ibc !=0 else float ('inf')

        print (f"  Computing consensus clustering...")
        Aall =agreement (partitions )/cfg .iter 
        anull =0.0 
        for col in range (partitions .shape [1 ]):
            bins =_histcounts (partitions [:,col ],numclust )
            probs =bins /N 
            anull +=np .sum (probs *((np .maximum (bins -1 ,0 ))/(N -1 )))
        A =Aall -anull /cfg .iter 
        ciu [:,numclust ]=consensus_und (A ,tau =0.0 ,reps =10 )
        print (f"  Finished k={numclust }")

    tempo =time .perf_counter ()-start 
    print (f"Optimization complete in {tempo :.2f} s")
    print (f"Saved results to {comm_dir /f'anneal_comm_{cfg .iter }iter.mat'}")

    save_mat (
    comm_dir /f"anneal_comm_{cfg .iter }iter.mat",
    {
    'randorder':randorder +1 ,
    'C_out_all':C_out_all ,
    'cost_out_all':cost_out_all ,
    'ciu':ciu ,
    'Obc_all':Obc_all ,
    'Ibc_all':Ibc_all ,
    'Dbc_all':Dbc_all ,
    'Ibc2_all':Ibc2_all ,
    'comm_sim':comm_sim ,
    'sim2yeo':sim2yeo ,
    'sim2yeo_max':sim2yeo_max ,
    'TCO_rat':TCO_rat ,
    'TCI_rat':TCI_rat ,
    'tempo':tempo ,
    'H':cfg .riter ,
    'T0':cfg .T0 ,
    'hfrac':cfg .hfrac ,
    'Texp':cfg .texp ,
    'riter':cfg .riter ,
    'iter':cfg .iter ,
    'samp':cfg .samp ,
    },
    )
    print ("Done.")


def main ()->None :
    print ("=== TC Optimization ===")
    base =Path (__file__ ).resolve ().parents [3 ]
    data_dir =base /'src'/'mat'
    out_dir =base /'src'/'out'
    comm_dir =out_dir /'optimized_comm'
    print (f"Data dir: {data_dir }")
    print (f"Output dir: {out_dir }")
    print (f"Comm dir: {comm_dir }")

    # Use quick-test config by default.
    cfg =AnnealingConfig .quick_test ()
    print (f"Config: iter={cfg .iter }, riter={cfg .riter }, samp={cfg .samp }")
    print ("Tip: increase iter/riter for full run")

    run_main_tcoptimization (data_dir ,out_dir ,comm_dir ,cfg )
    print ("=== Done ===")


if __name__ =='__main__':
    main ()
