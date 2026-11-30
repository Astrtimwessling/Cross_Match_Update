from astropy.table import Table
from collections import Counter

import numpy as np

catalog_dir = '/home/alab_student/Tim/Projects/Cross_Match_Update/Catalogs/'
output_dir = '/home/alab_student/Tim/Projects/Cross_Match_Update/Outputs'

Spatial_Matches = Table.read(output_dir + '/Seperation_Matching_Outputs/Seperation_Matched_Table.fits')
Spatial_Matches = Spatial_Matches[[x != 'PSR J0534+2200' for x in Spatial_Matches['Fermi_Name'].tolist()]] # Remove duplicate crab associated with Pulsar
Identification_Matches = Table.read(output_dir + '/Identification_Matching_Outputs/Identification_Match_Table.fits')

Spatial_Match_Names = list(zip(Spatial_Matches['Swift_Name'].tolist(), Spatial_Matches['Fermi_Name'].tolist()))
Identification_Match_Names = list(zip(Identification_Matches['Swift_Name'].tolist(), Identification_Matches['Fermi_Name'].tolist()))

Both_Matched = [x for x in Spatial_Match_Names if x in Identification_Match_Names]
Only_spatial_Matched = [x for x in Spatial_Match_Names if x not in Identification_Match_Names]

Only_id_Matched_mask = [x in Identification_Match_Names and x not in Spatial_Match_Names for x in Identification_Match_Names]
Id_Only_Match = Identification_Matches[Only_id_Matched_mask]
Id_Only_Match = Id_Only_Match[Id_Only_Match.argsort('Swift_RA')]

Id_Only_Matches = list(zip(Id_Only_Match['Swift_Name'].tolist(), Id_Only_Match['Fermi_Name'].tolist()))
All_Matches = Spatial_Match_Names + Id_Only_Matches

print(f"Number spatial and id matched: {len(Both_Matched)}, Number only spatial matched: {len(Only_spatial_Matched)}, Number only id matched: {len(Id_Only_Matches)}")
print(f"Total Matched: {len(All_Matches)}")

fermi_source_types = [x.strip() for x in Spatial_Matches['Fermi_Class'].tolist() + Id_Only_Match['Fermi_Class'].tolist()]
swift_source_types = Spatial_Matches['Swift_Class'].tolist() + Id_Only_Match['Swift_Class'].tolist()
Fermi_Blazars = ['BCU','BLL','FSRQ','fsrq','bll','bcu']
Swift_Blazars = ['BZQ','BZB','BZG','BZU', 'Beamed AGN', 'FSRQ', 'BZQ/Lense']

Fermi_Pulsars = ['PWN', 'PSR', 'pwn', 'psr', 'MSP']
Swift_Pulsars = ['Pulsar']

Fermi_Seyferts = ['nlsy1', 'sey', 'NLSY1']
Swift_Seyferts = ['Sy1','Sy1.9','Sy1.5','Sy2','Sy1.2','Sy1.8']

Fermi_HMXB = ['HMB', 'hmb', 'BIN']
Swift_HMXB = ['HMXB', 'XRB']

Fermi_LMXB = ['LMB', 'lmb', 'BIN']
Swift_LMXB = ['LMXB']

Fermi_Radio_Galaxy = ['RDG', 'rdg']
Swift_Radio_Galaxy = []

Fermi_Globular_Cluster = ['glc']
Swift_Globular_Cluster = ['GC']

Fermi_Galactic_Center = ['GC']
Swift_Galactic_Center = ['Galactic Center']

Fermi_Starburst_Galaxy = ['sbg']
Swift_Starburst_Galaxy = ['Starburst galaxy']

Fermi_SNR = ['snr']
Swift_SNR = ['SNR']

Fermi_Other_AGN = ['AGN', 'agn', 'css']
Swift_Other_AGN = ['Other AGN']

Fermi_Star = []
Swift_Star = ['CV']

Fermi_Types = [Fermi_Blazars, Fermi_Pulsars, Fermi_Seyferts, Fermi_HMXB, Fermi_LMXB, Fermi_Radio_Galaxy, Fermi_Globular_Cluster, Fermi_Galactic_Center, Fermi_Starburst_Galaxy, Fermi_SNR, Fermi_Other_AGN, Fermi_Star]
Swift_Types = [Swift_Blazars, Swift_Pulsars, Swift_Seyferts, Swift_HMXB, Swift_LMXB, Swift_Radio_Galaxy, Swift_Globular_Cluster, Swift_Galactic_Center, Swift_Starburst_Galaxy, Swift_SNR, Swift_Other_AGN, Swift_Star]

Fermi_Unknown = ['unk', '']
Swift_Unknown = ['Unknown', 'confused source', 'Unknown Star']

Flags = []

for i in range(len(All_Matches)):
    
    # Other AGN match as D with fsrq
    # LMXB with MSP is A 
    
    if All_Matches[i] in Both_Matched + Id_Only_Matches:
        for x in range(len(Fermi_Types)):
            if fermi_source_types[i] in Fermi_Types[x] and swift_source_types[i] in Swift_Types[x]:
                Flags.append('M') 
            elif fermi_source_types[i] not in Fermi_Types[x] and swift_source_types[i] in Swift_Types[x]:
                if (fermi_source_types[i] == 'AGN' and swift_source_types[i] == 'Sy1') or (fermi_source_types[i] == 'agn' and swift_source_types[i] == 'Sy1'):
                    Flags.append('M')
                                    
                elif fermi_source_types[i] not in Fermi_Unknown and swift_source_types[i] not in Swift_Unknown:
                    Flags.append('D')
                    
        if fermi_source_types[i] in Fermi_Unknown or swift_source_types[i] in Swift_Unknown:
            Flags.append('U')
                
    elif All_Matches[i] in Only_spatial_Matched:
        for x in range(len(Fermi_Types)):
            if fermi_source_types[i] in Fermi_Types[x] and swift_source_types[i] in Swift_Types[x]:
                Flags.append('M')
            elif fermi_source_types[i] not in Fermi_Types[x] and swift_source_types[i] in Swift_Types[x]:
                if (fermi_source_types[i] in ['bll', 'bcu'] and swift_source_types[i] in ['Sy1', 'Sy1.9', 'Sy1.5']) or (fermi_source_types[i] == 'MSP' and swift_source_types[i] == 'LMXB'):
                    if All_Matches[i][0] == 'NGC 4151':
                        Flags.append('F')
                    else:
                        Flags.append('A')
                
                elif fermi_source_types[i] not in Fermi_Unknown and swift_source_types[i] not in Swift_Unknown:
                    if All_Matches[i] == ('SNR G068.8+02.6', 'PSR J1952+3252'):
                        Flags.append('D')
                    else:
                        Flags.append('F')
                    
                    
                    

        if fermi_source_types[i] in Fermi_Unknown or swift_source_types[i] in Swift_Unknown:
            Flags.append('U')
            

print(Counter(Flags))

Swift_Names, Fermi_Names = zip(*All_Matches)

All_Matched_Swift_RA = Spatial_Matches['Swift_RA'].tolist() + Id_Only_Match['Swift_RA'].tolist()
All_Matched_Swift_Dec = Spatial_Matches['Swift_DEC'].tolist() + Id_Only_Match['Swift_DEC'].tolist()
All_Matched_Fermi_RA = Spatial_Matches['Fermi_RA'].tolist() + Id_Only_Match['Fermi_RA'].tolist()
All_Matched_Fermi_Dec = Spatial_Matches['Fermi_DEC'].tolist() + Id_Only_Match['Fermi_DEC'].tolist()
All_Matched_Sep = Spatial_Matches['Sep'].tolist() + Id_Only_Match['Sep'].tolist()

Match_Flag_Table = Table([Flags, Swift_Names, Fermi_Names, swift_source_types, fermi_source_types, All_Matched_Swift_RA, All_Matched_Swift_Dec, All_Matched_Fermi_RA, All_Matched_Fermi_Dec, All_Matched_Sep], names=['Flag', 'Swift_Name', 'Fermi_Name', 'Swift_Type', 'Fermi_Type', 'Swift_RA', 'Swift_DEC', 'Fermi_RA', 'Fermi_DEC', 'Sep'])
#Match_Flag_Table.pprint_all()
Match_Flag_Table.write(output_dir + '/Update_Match_Flagging.fits', overwrite=True)
