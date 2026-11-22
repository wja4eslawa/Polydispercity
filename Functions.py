import numpy as np
import itertools
import math

def g_c_gauss_star(f,k,sample_size):
    # Zimm-Schultz for analytics sampling f numbers for k
    arms = np.random.gamma(shape=k, scale=1.0 / k, size=(sample_size, f))
    # gyration radius
    Rg=((np.sum(arms**2,axis=1)*np.sum(arms,axis=1)/2)-(np.sum(arms**3,axis=1)/3))/(np.sum(arms,axis=1)**2)
    return 6*Rg/np.sum(arms,axis=1)

def g_c_DF_Comb(f,k,sample_size):
    # Zimm-Schultz for analytics sampling f numbers for k
    ratios=np.zeros(sample_size)
    return ratios

def g_c_DF_Pom_Pom(f,k,sample_size):
    # Zimm-Schultz for analytics sampling f numbers for k
    ratios=np.zeros(sample_size)
    return ratios

def g_c_DF_Star(f,k,sample_size):
    # Zimm-Schultz for analytics sampling f numbers for k
    arms = np.random.gamma(shape=k, scale=1.0 / k, size=(sample_size, f))
    #arms=np.ones((sample_size,f))
    # gyration radius EV contributions
    One_chain=lambda L:-(67/315)*L
    Two_chains=lambda L1,L2:-(67/315)*(-np.sqrt(L1 + L2)*L2**(7/2) - np.sqrt(L1 + L2)*L1**(7/2) + L1**4 + 4*L1**3*L2 + 6*L1**2*L2**2 + 4*L2**3*L1 + L2**4)/np.sqrt(L1+L2)
    Three_chains= lambda L1,L2,L3:(-(116*L3*np.sqrt(L1 + L2)*(L1 - L2)**2)/45 - (116*L1*np.sqrt(L3 + L2)*(L3 - L2)**2)/45 - (116*L2*np.sqrt(L1 + L3)*(L1 - L3)**2)/45 
                                   - (404*L1*L2*L3*(np.sqrt(L1 + L2) + np.sqrt(L3 + L2) + np.sqrt(L1 + L3)))/45 + 116*(L3 + L2)*L1**(5/2)/45 + 116*(L1 + L3)*L2**(5/2)/45 
                                   + (116*L3**(5/2)*(L1 + L2))/45 + (64*L1*L2**(3/2)*L3)/9 + (64*L2*L3*L1**(3/2))/9 + (64*L1*L3**(3/2)*L2)/9)
    # RG gauss
    R0=((np.sum(arms**2,axis=1)*np.sum(arms,axis=1)/2)-(np.sum(arms**3,axis=1)/3))
    term_1chain = np.sum(One_chain(arms), axis=1)

    # --- 2-Chain Term (Unordered pairs i < j) ---
    pairs = np.array(list(itertools.combinations(range(f), 2)))
    L1_p = arms[:, pairs[:, 0]]
    L2_p = arms[:, pairs[:, 1]]

    # Evaluates Two_chains across all realizations and pairs, multiplied by 2 for permutations
    term_2chain = np.sum(Two_chains(L1_p, L2_p), axis=1)

    # --- 3-Chain Term (Unordered triplets i < j < k) ---
    if f >= 3:
        triplets = np.array(list(itertools.combinations(range(f), 3)))
        L1_t = arms[:, triplets[:, 0]]
        L2_t = arms[:, triplets[:, 1]]
        L3_t = arms[:, triplets[:, 2]]

        # Evaluates Three_chains across all realizations and triplets, multiplied by 6 (3!) for permutations
        term_3chain = np.sum(Three_chains(L1_t, L2_t, L3_t), axis=1)
    else:
        term_3chain = 0.0
    total_ev = term_1chain + term_2chain + term_3chain
    ev_corrrection=3/4-(3/32)*(total_ev)/(R0*(np.sum(arms,axis=1)**(1/2)))
    RG=(R0/(np.sum(arms,axis=1)**2))*ev_corrrection
    RG_chain=(f/6)*((3/4)-(3/32)*(np.sum(One_chain(1))*6))
    ratios=RG/RG_chain
    #mean_ratio = np.mean(ratios)
   # sem_ratio = np.std(ratios, ddof=1) / np.sqrt(sample_size)
    return ratios

def analytical_prediction_DF_momo(f):
    arms=np.ones(f)
    # gyration radius EV contributions
    One_chain=lambda L:-(67/315)*L
    Two_chains=lambda L1,L2:-(67/315)*(-np.sqrt(L1 + L2)*L2**(7/2) - np.sqrt(L1 + L2)*L1**(7/2) + L1**4 + 4*L1**3*L2 + 6*L1**2*L2**2 + 4*L2**3*L1 + L2**4)/np.sqrt(L1+L2)
    Three_chains= lambda L1,L2,L3:(-(116*L3*np.sqrt(L1 + L2)*(L1 - L2)**2)/45 - (116*L1*np.sqrt(L3 + L2)*(L3 - L2)**2)/45 - (116*L2*np.sqrt(L1 + L3)*(L1 - L3)**2)/45 
                                   - (404*L1*L2*L3*(np.sqrt(L1 + L2) + np.sqrt(L3 + L2) + np.sqrt(L1 + L3)))/45 + 116*(L3 + L2)*L1**(5/2)/45 + 116*(L1 + L3)*L2**(5/2)/45 
                                   + (116*L3**(5/2)*(L1 + L2))/45 + (64*L1*L2**(3/2)*L3)/9 + (64*L2*L3*L1**(3/2))/9 + (64*L1*L3**(3/2)*L2)/9)
    # RG gauss
    R0=((np.sum(arms**2)*np.sum(arms)/2)-(np.sum(arms**3)/3))
    term_1chain = np.sum(One_chain(arms))

    # --- 2-Chain Term (Unordered pairs i < j) ---
    pairs = np.array(list(itertools.combinations(range(f), 2)))
    L1_p = arms[pairs[:, 0]]
    L2_p = arms[pairs[:, 1]]

    # Evaluates Two_chains across all realizations and pairs, multiplied by 2 for permutations
    term_2chain = np.sum(Two_chains(L1_p, L2_p))

    # --- 3-Chain Term (Unordered triplets i < j < k) ---
    if f >= 3:
        triplets = np.array(list(itertools.combinations(range(f), 3)))
        L1_t = arms[triplets[:, 0]]
        L2_t = arms[triplets[:, 1]]
        L3_t = arms[triplets[:, 2]]

        # Evaluates Three_chains across all realizations and triplets, multiplied by 6 (3!) for permutations
        term_3chain = np.sum(Three_chains(L1_t, L2_t, L3_t))
    else:
        term_3chain = 0.0
    total_ev = term_1chain + term_2chain + term_3chain
    ev_corrrection=3/4-(3/32)*(total_ev)/(R0*(np.sum(arms)**(1/2)))
    RG=(R0/(np.sum(arms)**2))*ev_corrrection
    RG_chain=(f/6)*((3/4)-(3/32)*(np.sum(One_chain(1))*6))
    ratios=RG/RG_chain
    #mean_ratio = np.mean(ratios)
   # sem_ratio = np.std(ratios, ddof=1) / np.sqrt(sample_size)
    return ratios


def other_helper(x):
    """Example of another function kept alongside averaging."""
    return x * 2


def averaging(
    f,
    k,
    analytical_prediction,
    target_rsem=1e-3,
    batch_size=1000,
    stop_event=None,
    progress_callback=None,
):
    print(f,k,batch_size)
    total_N = 0
    sum_g = 0.0
    sum_g2 = 0.0
    batches_run = 0

    while True:
        if stop_event is not None and stop_event.is_set():
            return None, None, total_N, "Stopped by user"

        if batches_run >= 100_000:
            return None, None, total_N, f"Reached max_batches ({100_000}) without hitting target RSEM"

        g_batch = np.asarray(analytical_prediction(f, k, batch_size), dtype=float)
        batches_run += 1
        total_N += g_batch.size

        sum_g += g_batch.sum()
        sum_g2 += (g_batch ** 2).sum()

        mean = sum_g / total_N
        variance = max(0.0, (sum_g2 / total_N) - (mean ** 2))
        sem = np.sqrt(variance / total_N)
        rsem = np.inf if mean == 0 else sem / abs(mean)

        if progress_callback is not None and batches_run % 10 == 0:
            progress_callback(total_N, mean, sem, rsem)
        if mean == 0:
            return float(mean), float(sem), total_N, "Will be avaliable in a later update"
        if rsem < target_rsem:
            return float(mean), float(sem), total_N, "Converged"