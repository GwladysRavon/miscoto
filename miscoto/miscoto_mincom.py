#!/usr/bin/env python
# -*- coding: utf-8 -*-

# Copyright (C) 2018-2024 Clémence Frioux & Arnaud Belcour - Inria Dyliss - Pleiade
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU Lesser General Public License for more details.

# You should have received a copy of the GNU Lesser General Public License
# along with this program. If not, see <http://www.gnu.org/licenses/>

import argparse
import sys
import os
import time
import logging
from miscoto import query, sbml, commons, utils
from os import listdir
from os.path import isfile, join
from clyngor.as_pyasp import TermSet, Atom
from xml.etree.ElementTree import ParseError
import clingo

logger = logging.getLogger(__name__)

###############################################################################
pusage = """
**1** from SBML files with or without a host metabolic model
miscoto mincom [-m host.sbml] -b symbiont_directory -s seeds.sbml -t targets.sbml -o option [-optim optimization] [--intersection] [--union] [--enumeration] [--onesol] [-n N] [--output]
\n
**2** from a pre-computed instance with possibly (additional) seeds or targets
miscoto mincom -a instance.lp -o option [-s seeds.sbml] [-t targets.sbml] [-optim optimization] [--intersection] [--union] [--enumeration] [--onesol] [-n N] [--output]
\n
Option -o is either 'soup' or 'minexch' depending on the wanted modeling method
\n
Option -optim is either 'cardinal' or 'subset' depending on the wanted optimization
""" # noqa
###############################################################################


def run_mincom(option=None, bacteria_dir=None, lp_instance_file=None,
               targets_file=None, seeds_file=None, host_file=None,
               optim ="cardinal", intersection=False, enumeration=False,
               union=False, onesol=False, n_sols=100, output_json=None):
    """Compute community selections in microbiota.

    option (str, optional): Defaults to None. Modeling type: 'soup'
        for uncompartmentalized, 'minexch' for compartmentalized
    bacteria_dir (str, optional): Defaults to None.
        Directory with symbionts metabolic networks
    lp_instance_file (str, optional): Defaults to None. ASP instance file
    targets_file (str, optional): Defaults to None. Targets file
    seeds_file (str, optional): Defaults to None. Seeds file
    host_file (str, optional): Defaults to None. Host metabolic network file
    optim (str, optional): Defaults to 'cardinal'. Optimization method
    intersection (bool, optional): Defaults to False.
        Compute intersection of solutions
    enumeration (bool, optional): Defaults to False.
        Compute enumeration of solutions
    union (bool, optional): Defaults to False. Compute union of solutions
    onesol (bool, optional): Defaults to False. Compute one optimal solution
    n_sols (int, optional): Defaults to 100.
        Maximum number of solutions to compute
    output_json (str, optional). Defaults to None. Ooutput file
    """
    start_time = time.time()
    results = {}

    seed_instance = False
    target_instance = False

    # checking option
    if option == "soup":
        encoding = commons.ASP_SRC_TOPO_SOUP
        encoding_minimize = commons.ASP_SRC_MINIMIZE_SOUP
    elif option == "minexch" and host_file == None:
        # Check if there is an ASP instance file.
        if lp_instance_file:
            if not os.path.isfile(lp_instance_file) :
                logger.critical('Instance file not found')
                sys.exit(1)
            with open(lp_instance_file, "r") as f:
                draft_in_file = [line for line in f if line if 'draft' in line]
            # Check if there is an host in the ASP instance file.
            if len(draft_in_file) == 0:
                encoding = commons.ASP_SRC_TOPO_RXN_MIN_EXCH_NOHOST
            else:
                encoding = commons.ASP_SRC_TOPO_RXN_MIN_EXCH
        else:
            encoding = commons.ASP_SRC_TOPO_RXN_MIN_EXCH_NOHOST
        encoding_minimize = commons.ASP_SRC_MINIMIZE_MIN_EXCH
    elif option == "minexch" and host_file != None:
        encoding = commons.ASP_SRC_TOPO_RXN_MIN_EXCH
        encoding_minimize = commons.ASP_SRC_MINIMIZE_MIN_EXCH
    else:
        logger.critical("invalid option choice")
        logger.info(pusage)
        quit()

    # case 1: instance is provided, just read targets and seeds if given
    if lp_instance_file:
        if not os.path.isfile(lp_instance_file) :
            logger.critical('Instance file not found')
            sys.exit(1)

        delete_lp_instance = False

        logger.info(
            "Instance provided, only seeds and targets will be added if given")
        if targets_file:
            logger.info('Reading targets from ' + targets_file)
            try:
                targetsfacts = sbml.readSBMLspecies_clyngor(targets_file, 'target')
            except FileNotFoundError:
                logger.critical('Targets file not found')
                sys.exit(1)
            except ParseError:
                logger.critical("Invalid syntax in SBML file: "+targets_file)
                sys.exit(1)
            lp_instance_targets = utils.to_file(targetsfacts)
            target_instance = True

        if seeds_file:
            logger.info('Reading seeds from ' + seeds_file)
            try:
                seedsfacts = sbml.readSBMLspecies_clyngor(seeds_file, 'seed')
            except FileNotFoundError:
                logger.critical('Seeds file not found')
                sys.exit(1)
            except ParseError:
                logger.critical("Invalid syntax in SBML file: "+seeds_file)
                sys.exit(1)
            lp_instance_seeds = utils.to_file(seedsfacts)
            seed_instance = True

    # case 2: read inputs from SBML files
    elif bacteria_dir and seeds_file and targets_file:
        if not os.path.isdir(bacteria_dir):
            logger.critical("Symbiont directory not found")
            sys.exit(1)

        delete_lp_instance = True

        if host_file:
            logger.info('Reading host network from ' + host_file)
            try:
                draftnet = sbml.readSBMLnetwork_symbionts_clyngor(host_file, 'host_metab_mod')
            except FileNotFoundError:
                logger.critical('Host file not found')
                sys.exit(1)
            except ParseError:
                logger.critical("Invalid syntax in SBML file: "+host_file)
                sys.exit(1)
            draftnet.add(Atom('draft', ["\"" + 'host_metab_mod' + "\""]))
        else:
            logger.warning('No host provided')
            draftnet = TermSet()
            draftnet.add(Atom('draft', ["\"" + 'host_metab_mod' + "\""]))

        logger.info('Reading seeds from ' + seeds_file)
        try:
            seeds = sbml.readSBMLspecies_clyngor(seeds_file, 'seed')
        except FileNotFoundError:
            logger.critical('Seeds file not found')
            sys.exit(1)
        except ParseError:
            logger.critical("Invalid syntax in SBML file: "+seeds_file)
            sys.exit(1)
        lp_instance = TermSet(draftnet.union(seeds))

        logger.info('Reading targets from '+ targets_file)
        try:
            targets = sbml.readSBMLspecies_clyngor(targets_file, 'target')
        except FileNotFoundError:
            logger.critical('Targets file not found')
            sys.exit(1)
        except ParseError:
            logger.critical("Invalid syntax in SBML file: "+targets_file)
            sys.exit(1)
        lp_instance = TermSet(lp_instance.union(targets))

        lp_instance_file = utils.to_file(lp_instance)

        logger.info('Reading bacterial networks from ' + bacteria_dir + '...')
        onlyfiles = [f for f in listdir(bacteria_dir) if isfile(join(bacteria_dir, f))]

        if len(onlyfiles) == 0:
            logger.critical('No bacterial networks in ' + bacteria_dir)
            sys.exit(1)

        for bacteria_file in onlyfiles:
            name = os.path.splitext(bacteria_file)[0]
            bacteria_path = os.path.join(bacteria_dir, bacteria_file)
            try:
                one_bact_model = sbml.readSBMLnetwork_symbionts_clyngor(bacteria_path, name)
                one_bact_model.add(Atom('bacteria', ["\"" + name + "\""]))
                utils.to_file(one_bact_model, lp_instance_file)
                logger.info('Done for ' + name)
            except:
                logger.info('Could not read file ' + name + ' will ignore it')

    else:
        logger.info(
            "ERROR missing input: missing instance or symbionts/targets/seeds")
        logger.info(pusage)
        quit()
        
    #ground the instance
    instances = [lp_instance_file]
    if target_instance:
        instances.append(lp_instance_targets)
    if seed_instance:
        instances.append(lp_instance_seeds)

    encodings = [encoding]

    if not onesol and not union and not enumeration and not intersection:
        logger.info(
            "No choice of solution provided. Will compute one optimal " +
            "solution by default"
        )
        onesol = True
    print_target = True
    results = {}
    if optim == 'cardinal':
        logger.info('\nFinding optimal communities for target production...')

        encodings.append(encoding_minimize)
        grounded_instance = query.get_grounded_communities_from_file(instances,
                                                                     encodings)
        optimum = ''
    # one solution
        if onesol:
            logger.info('\n*** ONE MINIMAL SOLUTION ***')
            one_model = query.get_communities_from_g(grounded_instance)
            score = one_model[1]
            optimum = ','.join(map(str, score))
            one_model = one_model[0]

            results_one = _dict_result_from_model(one_model, 'one_model',
                                                  print_target)
            logger.info('Minimal set of bacteria of size ' +
                        str(len(results_one['one_model_bacteria'])))
            logger.info("\n".join(results_one['one_model_bacteria']))
            exchanged = results_one['one_model_exchanged']
            if len(exchanged) >= 1:
                logger.info('Minimal set of exchanges of size => ' +
                            str(sum(len(v) for v in exchanged.values())))
                _logger_exchanges(exchanged)

            results.update(results_one)
            print_target = False

    # union of solutions
        if union:
            logger.info('\n*** UNION OF MINIMAL SOLUTIONS ***')
            try:
                union_m = query.get_communities_from_g(grounded_instance,
                                                       mode='union',
                                                       optimum=optimum)
            except IndexError:
                logger.error(
                "No stable model was found. Possible troubleshooting: no " + \
                    "harmony between names for identical metabolites " + \
                        "among host and microbes"
                )
                quit()
            union_score = union_m[1]
            optimum_union = ','.join(map(str, union_score))
            union_m = union_m[0]

            results_union = _dict_result_from_model(union_m, 'union',
                                                    print_target)
            results_union['score_optimum_union'] = optimum_union
            logger.info('Union of minimal sets of bacteria, with optimum = ' +
                        optimum_union + ' comprises ' +
                        str(len(results_union['union_bacteria'])) +
                        ' bacteria')
            logger.info("\n".join(results_union['union_bacteria']))
            union_exchanged = results_union['union_exchanged']
            if len(union_exchanged) >= 1:
                logger.info('\nExchanges in union => ' +
                            str(sum(len(v) for v in union_exchanged.values())))
                _logger_exchanges(union_exchanged)

            results.update(results_union)
            print_target = False

    # intersection of solutions
        if intersection:
            logger.info('\n*** INTERSECTION OF MINIMAL SOLUTIONS ***')
            intersection_m = \
                query.get_communities_from_g(grounded_instance,
                                             mode='intersection',
                                             optimum=optimum)
            intersection_score = intersection_m[1]
            optimum_inter = ','.join(map(str, intersection_score))
            intersection_m = intersection_m[0]

            results_inter = _dict_result_from_model(intersection_m, 'inter',
                                                    print_target)
            results_inter['score_optimum_inter'] = optimum_inter
            logger.info('Intersection of minimal sets of bacteria, ' +
                        'with optimum = ' + optimum_inter + ' comprises ' +
                        str(len(results_inter['inter_bacteria'])) +
                        ' bacteria')
            logger.info("\n".join(results_inter['inter_bacteria']))
            inter_exchanged = results_inter['inter_exchanged']
            if len(inter_exchanged) >= 1:
                logger.info('\nExchanges in intersection => ' +
                            str(sum(len(v) for v in inter_exchanged.values())))
                _logger_exchanges(inter_exchanged)

            results.update(results_inter)
            print_target = False

    # enumeration of all solutions
        if enumeration:
            logger.info('\n*** ENUMERATION OF MINIMAL SOLUTIONS ***')
            all_models = query.get_communities_from_g(grounded_instance,
                                                      mode='enumeration',
                                                      optimum=optimum,
                                                      n_sols=n_sols)
            count = 1

            results['enum_bacteria']  = {}
            results['enum_exchanged'] = {}
            results['enum_targetsproducers'] = {}
            for model in all_models:
                tmp = _dict_result_from_model(model, 'enum', print_target)
                logger.info('\nSolution ' + str(count))
                logger.info("\t" + str(len(tmp['enum_bacteria'])) +
                            " bacterium(ia) in solution " + str(count))
                for elem in tmp['enum_bacteria']:
                    logger.info("\t" + elem)
                enum_exchanged_this_sol = tmp['enum_exchanged']
                if len(enum_exchanged_this_sol) >= 1:
                    logger.info("\t" + str(sum(len(v) for v in
                                enum_exchanged_this_sol.values())) +
                                " exchange(s) in solution " + str(count))
                    _logger_exchanges(enum_exchanged_this_sol)
                results['enum_exchanged'][count] = tmp['enum_exchanged']
                results['enum_bacteria'][count] = tmp['enum_bacteria']
                results['enum_targetsproducers'][count] = \
                    tmp['enum_targetsproducers']
                count += 1
                print_target = False
            results['newly_prod'] = tmp['newly_prod']
            results['still_unprod'] = tmp['still_unprod']
            results['producible'] = tmp['producible']

# subset minimal solutions
    elif optim == 'subset':
        logger.info('\nFinding subset minimal communities for target ' +
                    'production...')
        logger_enum = False
        if enumeration:
            logger_enum = True

        if option == 'soup':
            grounded_instance = \
                query.get_grounded_communities_from_file(instances, encodings)

            if union or intersection:
                enumeration = True

            if onesol:
                logger.info('\n*** ONE SUBSET MINIMAL SOLTUTION ***')
                one_model = query.get_communities_from_g(grounded_instance,
                                                         optim='subset',
                                                         n_sols=1)
                one_model = list(one_model)[0]

                results_one = _dict_result_from_model(one_model, 'one_model',
                                                      print_target)
                logger.info('Minimal set of bacteria of size ' +
                            str(len(results_one['one_model_bacteria'])))
                logger.info("\n".join(results_one['one_model_bacteria']))
                results.update(results_one)
                print_target = False

            if enumeration:
                if logger_enum:
                    logger.info('\n*** ENUMERATION OF SUBSET MINIMAL ' +
                                'SOLUTIONS ***')

                all_models = \
                    query.get_communities_from_g(grounded_instance,
                                                 optim='subset',
                                                 n_sols=n_sols)
                count = 1

                results['enum_bacteria']  = {}
                results['enum_exchanged'] = {}
                results['enum_targetsproducers'] = {}
                for model in all_models:
                    tmp = _dict_result_from_model(model, 'enum', print_target)
                    if logger_enum:
                        logger.info('\nSolution ' + str(count))
                        logger.info("\t" + str(len(tmp['enum_bacteria'])) +
                                    " bacterium(ia) in solution " + str(count))
                        for elem in tmp['enum_bacteria']:
                            logger.info("\t" + elem)

                    results['enum_bacteria'][count] = tmp['enum_bacteria']
                    results['enum_targetsproducers'][count] = \
                        tmp['enum_targetsproducers']
                    count += 1
                    print_target = False
                    results['newly_prod'] = tmp['newly_prod']
                    results['still_unprod'] = tmp['still_unprod']
                    results['producible'] = tmp['producible']

            if union:
                logger.info('\n*** UNION OF SUBSET MINIMAL SOLUTIONS ***')

                bacts = results['enum_bacteria'].values()
                results['union_bacteria'] = list(set.union(*map(set, bacts)))
                results['union_targetsproducers'] = {}
                producers = {}
                for target in results['producible']:
                    producers[target] = []
                targetsproducers = \
                    list(results['enum_targetsproducers'].values())
                [producers[target].extend(dico[target]) for dico in
                 targetsproducers for target in dico.keys()]

                for target in results['producible']:
                    results['union_targetsproducers'][target] = \
                        list(set(producers[target]))

                logger.info('Union of subsets of bacteria comprises ' +
                            str(len(results['union_bacteria'])) +
                            ' bacteria')
                logger.info("\n".join(results['union_bacteria']))

            if intersection:
                logger.info('\n*** INTERSECTION OF SUBSET MINIMAL SOLUTIONS' +
                            ' ***')
                bacts = results['enum_bacteria'].values()
                results['inter_bacteria'] = list(set.intersection(*map(set,
                                                                       bacts)))
                results['inter_targetsproducers'] = {}
                producers = {}
                for target in results['producible']:
                    producers[target] = []
                targetsproducers = \
                    list(results['enum_targetsproducers'].values())
                [producers[target].extend(dico[target]) for dico in
                 targetsproducers for target in dico.keys()]

                for target in results['producible']:
                    if set(producers[target]).issubset(
                            results['inter_bacteria']):
                        results['inter_targetsproducers'][target] = \
                            list(set(producers[target]))

                logger.info('Intersection of subsets of bacteria comprises '
                            + str(len(results['inter_bacteria'])) +
                            ' bacteria')
                logger.info("\n".join(results['inter_bacteria']))

        elif option == 'minexch':
            if onesol:
                n_sols = 1
            if enumeration:
                logger_enum = True
            if union or intersection:
                enumeration = True

            clingo_options = query._get_clingo_options_str('subset').split(' ')
            clingo_options.append('--warn=none')
            clingo_options.append(f'-n {n_sols}')

            ctrl_bact = clingo.Control(clingo_options)
            ctrl_bact.load(commons.ASP_SRC_TOPO_SOUP)
            for file in instances:
                ctrl_bact.load(file)
            ctrl_bact.ground([("base",[])])

            clingo_options = query._get_clingo_options_str('subset').split(' ')
            clingo_options.append('--warn=none')
            clingo_options.append('-n 1')

            exch_asp_files = instances.copy()
            exch_asp_files.extend([encoding, commons.ASP_SRC_SUBSET_MIN_EXCH])
            exch_asp_files.append(commons.ASP_SRC_SUBSET_EXTERNAL)            
            ctrl_exch = clingo.Control(clingo_options)
            for file in exch_asp_files:
                ctrl_exch.load(file)
            ctrl_exch.ground([("base",[])])

            if onesol:
                logger.info('\n*** ONE SUBSET MINIMAL SOLTUTION ***')
                with ctrl_bact.solve(yield_=True) as h_bacts:
                    for model_bacts in h_bacts:

                        bacts_set = model_bacts.symbols(shown=True)
                        # enforce bacts
                        for bact in bacts_set:
                            if bact.name == 'chosen_bacteria':
                                ctrl_exch.assign_external(bact, True)

                        with ctrl_exch.solve(yield_=True) as h_exch:
                            for model_exch in h_exch:
                                exch_set = model_exch.symbols(shown=True)
                                results_one = _dict_result_from_symbols(
                                    exch_set, 'one_model', print_target
                                    )
                        logger.info('Minimal set of bacteria of size ' +
                                    str(len(
                                        results_one['one_model_bacteria'])))
                        logger.info("\n".join(
                            results_one['one_model_bacteria']))
                        exchanged = results_one['one_model_exchanged']
                        if len(exchanged) >= 1:
                            logger.info('Minimal set of exchanges of size => ' +
                                        str(sum(len(v) for
                                                v in exchanged.values())))
                            _logger_exchanges(exchanged)
                        results.update(results_one)
                        print_target = False
                        for bact in bacts_set:
                            if bact.name == 'chosen_bacteria':
                                ctrl_exch.assign_external(bact, False)

            if enumeration:
                count = 1
                results['enum_bacteria']  = {}
                results['enum_exchanged'] = {}
                results['enum_targetsproducers'] = {}
                dict_exch = {}

                if logger_enum:
                    logger.info('\n*** ENUMERATION OF SUBSET MINIMAL ' +
                                'SOLUTIONS ***')
                with ctrl_bact.solve(yield_=True) as h_bacts:
                    for model_bacts in h_bacts:

                        bacts_set = model_bacts.symbols(shown=True)
                        # enforce bacts
                        for bact in bacts_set:
                            if bact.name == 'chosen_bacteria':
                                ctrl_exch.assign_external(bact, True)

                        with ctrl_exch.solve(yield_=True) as h_exch:
                            for model_exch in h_exch:
                                exch_set = model_exch.symbols(shown=True)
                                tmp = _dict_result_from_symbols(exch_set,
                                                                'enum',
                                                                print_target)

                        results['enum_bacteria'][count] = tmp['enum_bacteria']
                        results['enum_targetsproducers'][count] = \
                            tmp['enum_targetsproducers']
                        results['newly_prod'] = tmp['newly_prod']
                        results['still_unprod'] = tmp['still_unprod']
                        results['producible'] = tmp['producible']
                        enum_exchanged_this_sol = tmp['enum_exchanged']
                        if logger_enum:
                            logger.info('\nSolution ' + str(count))
                            logger.info("\t" + str(len(tmp['enum_bacteria'])) +
                                        " bacterium(ia) in solution "
                                        + str(count))
                            for elem in tmp['enum_bacteria']:
                                logger.info("\t" + elem)

                            if len(enum_exchanged_this_sol) >= 1:
                                logger.info("\t" + str(sum(len(v) for v in
                                        enum_exchanged_this_sol.values())) +
                                        " exchange(s) in solution " +
                                        str(count))
                                _logger_exchanges(enum_exchanged_this_sol)
                        tmp_list = _list_of_exchanges(enum_exchanged_this_sol)
                        results['enum_exchanged'][count] = tmp['enum_exchanged']
                        dict_exch[count] = tmp_list
                        count += 1
                        print_target = False
                        for bact in bacts_set:
                            if bact.name == 'chosen_bacteria':
                                ctrl_exch.assign_external(bact, False)

            if union:
                logger.info('\n*** UNION OF SUBSET MINIMAL SOLUTIONS ***')
                bacts = results['enum_bacteria'].values()
                results['union_bacteria'] = list(set.union(*map(set, bacts)))
                results['union_targetsproducers'] = {}
                producers = {}
                for target in results['newly_prod']:
                    producers[target] = []
                targetsproducers = \
                    list(results['enum_targetsproducers'].values())
                [producers[target].extend(dico[target]) for dico in
                  targetsproducers for target in dico.keys()]

                for target in results['newly_prod']:
                    results['union_targetsproducers'][target] = \
                        list(set(producers[target]))

                logger.info('Union of subsets of bacteria comprises ' +
                            str(len(results['union_bacteria'])) +
                            ' bacteria')
                logger.info("\n".join(results['union_bacteria']))
                union_exch = list(set.union(*map(set, dict_exch.values())))
                nb_exch = sum([len(exch.split(',')) for exch in union_exch])
                if len(union_exch) >= 1:
                    logger.info(f'\nExchanges in union => {nb_exch}')
                    logger.info('\n'.join(union_exch))

            if intersection:
                logger.info('\n*** INTERSECTION OF SUBSET MINIMAL SOLUTIONS' +
                            ' ***')
                bacts = results['enum_bacteria'].values()
                results['inter_bacteria'] = list(set.intersection(*map(set,
                                                                       bacts)))
                results['inter_targetsproducers'] = {}
                producers = {}
                for target in results['newly_prod']:
                    producers[target] = []
                targetsproducers = \
                    list(results['enum_targetsproducers'].values())
                [producers[target].extend(dico[target]) for dico in
                  targetsproducers for target in dico.keys()]

                for target in results['newly_prod']:
                    if set(producers[target]).issubset(
                            results['inter_bacteria']):
                        results['inter_targetsproducers'][target] = \
                            list(set(producers[target]))

                logger.info('Intersection of subsets of bacteria comprises '
                            + str(len(results['inter_bacteria'])) +
                            ' bacteria')
                logger.info("\n".join(results['inter_bacteria']))
                inter_exch = list(set.intersection(*map(set,
                                                        dict_exch.values())))
                nb_exch = sum([len(exch.split(',')) for exch in inter_exch])
                if len(inter_exch) >= 1:
                    logger.info(f'\nExchanges in intersection => {nb_exch}')
                    logger.info('\n'.join(inter_exch))

    print(encodings)
    if delete_lp_instance == True:
        os.unlink(lp_instance_file)

    if output_json:
        utils.to_json(results, output_json)
        logger.info(f"Export of results in {output_json}.")

    logger.info("--- %s seconds ---" % (time.time() - start_time))
    utils.clean_up()

    return results


def _dict_result_from_model(model, mode, print_target):
    """"Create dict from model.

    Args:
        model (TermSet): Solution from clingo
        mode (str): Type of solutions computed
        print_target (bool): Whether print target info or not

    Returns
        results (dict): Results
    """
    still_unprod = []
    bacteria = []
    newly_prod = []
    prod_targets = []
    exchanged = {}
    target_producers = {}
    for pred in model:
        if pred == 'unproducible_target':
            for a in model[pred, 1]:
                still_unprod.append(a[0])
        elif pred == 'newly_producible_target':
            for a in model[pred, 1]:
                newly_prod.append(a[0])
        elif pred == 'producible_target':
            for a in model[pred, 1]:
                prod_targets.append(a[0])
        elif pred == 'chosen_bacteria':
            for a in model[pred, 1]:
                bacteria.append(a[0])
        elif pred == 'exchanged':
            for a in model[pred, 4]:
                # exchanged[(from,to)]=[(what,compartto);(what,compartto)]
                if (a[2], a[3]) in exchanged:
                    exchanged[(a[2], a[3])].append(a[0])
                else:
                    exchanged[(a[2], a[3])] = []
                    exchanged[(a[2], a[3])].append(a[0])
        elif pred == 'target_producer_coop_selectedcom':
            for a in model[pred, 2]:
                if not a[1] in target_producers:
                    target_producers[a[1]] = [a[0]]
                else:
                    target_producers[a[1]].append(a[0])

    if print_target:
        logger.info(str(len(newly_prod)) + ' newly producible target(s):')
        logger.info("\n".join(newly_prod))
        logger.info('Still ' + str(len(still_unprod)) +
                    ' unproducible target(s):')
        logger.info("\n".join(still_unprod))    

    results = {}
    results[f'{mode}_targetsproducers'] = target_producers
    if mode == 'one_model':
        results[f'{mode}'] = model
    results[f'{mode}_exchanged'] = exchanged
    results[f'{mode}_bacteria'] = bacteria
    results['still_unprod'] = still_unprod
    results['newly_prod'] = newly_prod
    results['producible'] = prod_targets

    return results


def _dict_result_from_symbols(symbols, mode, print_target):
    """"Create dict from model.

    Args:
        symbols (SymbolSequence): Solution from clingo
        mode (str): Type of solutions computed
        print_target (bool): Whether print target info or not

    Returns
        results (dict): Results
    """
    still_unprod = []
    bacteria = []
    newly_prod = []
    prod_targets = []
    exchanged = {}
    target_producers = {}
    for symb in symbols:
        if symb.name == 'unproducible_target':
            still_unprod.append(symb.arguments[0].string)
        elif symb.name == 'newly_producible_target':
            newly_prod.append(symb.arguments[0].string)
        elif symb.name == 'producible_target':
            prod_targets.append(symb.arguments[0].string)
        elif symb.name == 'chosen_bacteria':
            bacteria.append(symb.arguments[0].string)
        elif symb.name == 'exchanged':
            a = symb.arguments
            if (a[2].string, a[3].string) in exchanged:
                exchanged[(a[2].string, a[3].string)].append(a[0].string)
            else:
                exchanged[(a[2].string, a[3].string)] = []
                exchanged[(a[2].string, a[3].string)].append(a[0].string)
        elif symb.name == 'target_producer_coop_selectedcom':
            a = symb.arguments
            if not a[1].string in target_producers:
                target_producers[a[1].string] = [a[0].string]
            else:
                target_producers[a[1]].append(a[0].string)

    if print_target:
        logger.info(str(len(newly_prod)) + ' newly producible target(s):')
        logger.info("\n".join(newly_prod))
        logger.info('Still ' + str(len(still_unprod)) +
                    ' unproducible target(s):')
        logger.info("\n".join(still_unprod))    

    results = {}
    results[f'{mode}_targetsproducers'] = target_producers
    results[f'{mode}_exchanged'] = exchanged
    results[f'{mode}_bacteria'] = bacteria
    results['still_unprod'] = still_unprod
    results['newly_prod'] = newly_prod
    results['producible'] = prod_targets

    return results


def _logger_exchanges(dict_exchanged):
    """Add logger informationn regarding exchanges.

    Args:
        dict_exchanged (dict): Dict of exchanges
    """
    for fromto in dict_exchanged:
        logger.info(f'\texchange(s) from {fromto[0]} to {fromto[1]} = ' + \
                    f"{','.join(dict_exchanged[fromto])}")


def _list_of_exchanges(dict_exchanged):
    """Create list exchange strings.

    Args:
        dict_exchanged (dict): Dict of exchanges

    Returns
        list_exch (list): list of the exchanges
    """
    list_exch = []
    for fromto in dict_exchanged:
        list_exch.append(f'\texchange(s) from {fromto[0]} to {fromto[1]} ' + \
                         f"= {','.join(dict_exchanged[fromto])}")
    return list_exch
