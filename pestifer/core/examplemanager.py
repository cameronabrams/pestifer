# Author: Cameron F. Abrams <cfa22@drexel.edu>

""" 
A module for managing example input files in pestifer.
This module provides the :class:`ExampleManager` class, which allows users to check out example YAML files,
report the list of examples, and manage example resources.

ExampleManager does not directly manage the example documentation, but it relies on the :class:`SphinxExampleManager` 
class to handle the documentation side of things.
"""

import logging
import os
import re
import shutil
import yaml

from pathlib import Path

from .artifacts import *
from .example import Example, ExampleList
from ..sphinxext.sphinx_examplemanager import SphinxExampleManager
from ..util.formatvalidator import FormatValidator

logger = logging.getLogger(__name__)

_UNIPROT = re.compile(r'^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$')


def source_db_for_id(db_id: str) -> str | None:
    """``'rcsb'`` for a 4-character PDB id, ``'alphafold'`` for a UniProt accession, else ``None``.

    One rule for ``new-system`` and its ``--inspect``: both used to test only for a leading P or O,
    though UniProt accessions also start with A-N and Q-Z, and the written config never said
    ``source: alphafold`` at all.
    """
    if len(db_id) == 4 and db_id[0].isdigit():
        return 'rcsb'
    if _UNIPROT.match(db_id.upper()):
        return 'alphafold'
    return None


class ExampleManager:
    """
    A class for managing example YAML input files in pestifer.
    This class provides methods to check out example YAML files, report the list of examples, and manage example resources.
    Each example has a root folder that lives in `examples_path`.
    
    Parameters
    ----------
    example_path : str
        The path to the directory containing example root folders.
    docs_path : str
        The path to the directory containing documentation files. This is passed directly to the :class:`SphinxExampleManager` class.
        If not provided, the documentation management is not enabled.
    """

    def __init__(self, examples_path: str | Path | None = None, 
                       docs_source_path: str | Path | None = None):
        if not examples_path:
            raise ValueError('You must provide a path to the directory containing example input files')
        if not os.path.isdir(examples_path):
            logger.debug(f'Directory "{examples_path}" does not exist; creating it')
            os.makedirs(examples_path)
        self.root_folder_format_validator = FormatValidator(Example.folder_name_format, greedy=True, flexible_ws=True)
        self.path = Path(examples_path).absolute()
        self.examples: ExampleList = ExampleList([])
        for efolder in self.path.iterdir():
            if efolder.is_dir() and self.root_folder_format_validator.fullmatch(efolder.name):
                example_id = self.root_folder_format_validator.extract(efolder.name).get("example_id")
                inputsfolder = efolder / Example.inputs_subdir
                yaml_inputs = list(inputsfolder.glob('*.yaml')) if inputsfolder.is_dir() else []
                title = 'No title provided'
                db_id = None
                shortname = None
                if len(yaml_inputs) == 0:
                    logger.warning(f'No YAML files found in {inputsfolder}')
                elif len(yaml_inputs) > 1:
                    logger.warning(f'Multiple YAML files found in {inputsfolder}: {yaml_inputs}')
                else:
                    main_input_script = yaml_inputs[0]
                    shortname = main_input_script.name.replace('.yaml', '')
                    title, db_id = Example._get_implied_metadata(main_input_script)
                if shortname:
                    self.examples.append(Example(
                        example_id=example_id,
                        title=title,
                        shortname=shortname,
                        db_id=db_id
                    ))
        # Path.iterdir() yields filesystem order, so sort by the numeric id: the listing
        # is presented as an ordered table, and downstream iteration over self.examples
        # (copy_from, report_examples) should not depend on directory layout.
        self.examples.sort(by=['example_id'])
        if docs_source_path:
            # create the SphinxExampleManager instance if docs_source_path is provided
            self.sphinx_example_manager = SphinxExampleManager(docs_source_path=Path(docs_source_path).absolute())
        else:
            self.sphinx_example_manager = None

    def examplefolderpath(self, example: Example) -> Path:
        return self.path / example.rootfolderpath

    def scriptpath(self, example: Example) -> Path:
        return self.path / example.scriptpath
    
    def inputspath(self, example: Example) -> Path:
        return self.path / example.inputspath

    def auxpath(self, example: Example) -> Path:
        return self.path / example.auxpath

    def outputspath(self, example: Example) -> Path:
        return self.path / example.outputspath

    def checkout_example(self, example_id: int | str) -> Example:
        """
        Copy example YAML file and associated companion files by example ID to the current working directory.

        Parameters
        ----------
        example_id : int | str
            The ID of the example to check out, or its shortname.

        Returns
        -------
        Example
            The example that was checked out.

        Raises
        ------
        KeyError
            If no example matches the given id or shortname.
        FileNotFoundError
            If the example YAML file does not exist in the specified path.
        """
        example = self.examples.resolve(example_id)
        with open(example.scriptname, 'w') as f:
            f.write(self.scriptpath(example).read_text())
        # copy companion files: any other files directly in inputs/, plus every file in inputs/aux/
        # (the auxiliary helper scripts).  All are flattened into the CWD so they run together.
        companions = [p for p in self.inputspath(example).glob('*')
                      if p.is_file() and p.name != example.scriptname]
        aux_folder = self.auxpath(example)
        if aux_folder.is_dir():
            companions += [p for p in aux_folder.glob('*') if p.is_file()]
        for p in companions:
            shutil.copy(p, os.getcwd())
        logger.info(f'Checked out example {example_id} from {self.path.name} to current working directory {os.getcwd()}')
        return example

    def new_example_yaml(self, db_id: str = 'ABCD', build_type: str = 'minimal', outputfilename: str = None, title: str = '', findings=None, active_mods=None, pipeline_tasks=None):
        """
        Generate a new example YAML file based on an existing example template.  The id can be a 4-character PDB ID or a UniProt accession (for its AlphaFold model).  The build_type can be either 'minimal' or 'full', which determines whether the generated YAML file contains only the psfgen task or all tasks including termination.

        Parameters
        ----------
        db_id : str, optional
            The ID for the new example YAML file. It can be a 4-character PDB ID or a UniProt accession. Default is 'ABCD'.
        build_type : str, optional
            The type of build for the new example YAML file. It can be either 'minimal' or 'full'. Default is 'minimal'.

        """
        source = source_db_for_id(db_id)
        if source is None:
            raise ValueError(f'Invalid id {db_id} for new example YAML; must be a 4-character PDB ID '
                             f'or a UniProt accession (for its AlphaFold model)')
        idtype = 'PDB' if source == 'rcsb' else 'Alphafold'
        # Scaffold from a dedicated, structure-neutral template -- NOT an arbitrary
        # example.  self.examples is populated in filesystem-iteration order, so
        # self.examples[0] is nondeterministic and previously leaked whatever
        # directives that example carried (e.g. subtilisin's "CA CAL" calcium
        # aliases) into every generated config.
        template_yaml_path = self.path.parent / 'templates' / 'new_system.yaml'
        with open(template_yaml_path, 'r') as f:
            try:
                example_config = yaml.safe_load(f)
            except yaml.YAMLError as e:
                raise ValueError(f'Invalid YAML file {template_yaml_path}: {e}')
        example_config['title'] = title if title else f'New template pestifer config for id {db_id} ({idtype})'
        # An interactively-built pipeline supplies its own downstream tasks, so scaffold from just
        # fetch + psfgen (as for a minimal build) and append the chosen pipeline below.
        if build_type == 'minimal' or pipeline_tasks is not None:
            fetch_task = example_config['tasks'][0]
            example_config['tasks'] = [fetch_task, example_config['tasks'][1]]  # keep only fetch + psfgen
        example_config['tasks'][0]['fetch']['sourceID'] = db_id
        # fetch defaults to RCSB; without this a UniProt id was looked up there and failed
        example_config['tasks'][0]['fetch']['source'] = source
        if build_type == 'full':
            example_config['tasks'][-1]['terminate']['basename'] = f'my_{db_id.lower()}'
            example_config['tasks'][-1]['terminate']['package']['basename'] = f'my_{db_id.lower()}'
        if findings is not None and findings.source_format == 'cif':
            # match the fetch format to what was actually inspected (a CIF-only structure)
            example_config['tasks'][0]['fetch']['source_format'] = 'cif'
        if active_mods is not None:
            # interactive walkthrough: inject the user's chosen mods as ACTIVE config
            self._apply_active_mods(example_config['tasks'], active_mods)
        elif findings is not None and findings.interior_gaps():
            # annotate mode: interior missing loops are built and closed automatically -- add an
            # active `ligate` task right after psfgen so the generated config actually closes them.
            pi = next(i for i, t in enumerate(example_config['tasks']) if 'psfgen' in t)
            example_config['tasks'].insert(pi + 1, {'ligate': {'method': 'ccd'}})
        if pipeline_tasks is not None:
            example_config['tasks'].extend(pipeline_tasks)
        if outputfilename:
            output_yaml = outputfilename
        else:
            output_yaml = f'{db_id.lower()}.yaml'
        text = yaml.dump(example_config, default_flow_style=False, sort_keys=False)
        if active_mods is None and findings is not None and not findings.is_empty():
            text = self._inject_inspection_annotation(text, findings)
        with open(output_yaml, 'w') as f:
            f.write(text)
        logger.info(f'Generated new example YAML file {output_yaml} for id {db_id} ({idtype})')
        if active_mods is not None:
            src = active_mods.get('source', {})
            tt = active_mods.get('sequence', {}).get('terminal_tails', {})
            n_tail = len(tt.get('n', [])) + len(tt.get('c', []))
            ba = src.get('biological_assembly')
            parts = [f'biological_assembly {ba}' if ba is not None else None,
                     f'{len(src.get("exclude", []))} exclude rule(s)' if src.get('exclude') else None,
                     f'{n_tail} tail chain(s)' if n_tail else None,
                     f'{len(active_mods.get("mods", {}).get("mutations", []))} mutation(s)'
                     if active_mods.get('mods', {}).get('mutations') else None,
                     f'{len(active_mods.get("mods", {}).get("substitutions", []))} stub(s)'
                     if active_mods.get('mods', {}).get('substitutions') else None,
                     f'{len(active_mods.get("mods", {}).get("deletions", []))} deletion(s)'
                     if active_mods.get('mods', {}).get('deletions') else None,
                     'ligate task' if active_mods.get('add_ligate') else None]
            logger.info(f'--interactive: applied {", ".join(p for p in parts if p)} in {output_yaml}')
        elif findings is not None:
            n_gap = len(findings.interior_gaps())
            n_tail = sum(1 for r in findings.missing_runs if r.kind in ('N', 'C'))
            logger.info(f'--inspect: {n_gap} interior gap(s), {n_tail} terminal tail run(s), '
                        f'{len(findings.mutations)} engineered mutation(s), '
                        f'{len(findings.excisions)} cloning/tag run(s) annotated in {output_yaml}')

    @staticmethod
    def _apply_active_mods(tasks: list, active_mods: dict) -> None:
        """Inject the interactively-chosen mods as active config: a ``sequence:`` block under the
        psfgen ``source:``, a ``mods:`` block as a sibling of ``source:``, and (optionally) a
        ``ligate`` task right after psfgen."""
        pi = next(i for i, t in enumerate(tasks) if 'psfgen' in t)
        psfgen = tasks[pi].get('psfgen')
        if psfgen is None:
            psfgen = {}
            tasks[pi]['psfgen'] = psfgen
        if active_mods.get('source'):
            # direct source keys (biological_assembly, exclude); overwrite the template default
            psfgen.setdefault('source', {}).update(active_mods['source'])
        if active_mods.get('sequence'):
            src = psfgen.setdefault('source', {})
            src.setdefault('sequence', {}).update(active_mods['sequence'])
        if active_mods.get('mods'):
            psfgen.setdefault('mods', {}).update(active_mods['mods'])
        if active_mods.get('add_ligate'):
            tasks.insert(pi + 1, {'ligate': {'method': 'ccd'}})

    @staticmethod
    def _inject_inspection_annotation(text: str, findings) -> str:
        """Insert the inspection findings (as YAML comment lines) into the dumped config, right after
        the psfgen ``source:``'s ``biological_assembly`` line."""
        lines = text.splitlines()
        out = []
        injected = False
        for line in lines:
            out.append(line)
            if not injected and line.strip().startswith('biological_assembly:'):
                out.extend(findings.annotation_lines())
                injected = True
        if not injected:      # template changed; fall back to appending
            out.extend([''] + findings.annotation_lines(indent=''))
        return '\n'.join(out) + '\n'

    def report_examples(self, header=False, formatter=r'{:>7s}  {:>8s}  {:<30s}  {}'):
        """
        Generate a report of the available examples in the examples list.
        
        Parameters
        ----------
        header : bool, optional
            If True, include a header in the report. Default is False.
        formatter : str, optional
            A format string for the report. Default is a string that formats the index, name, and title of each example. Default is ``r'{:>7s}    {:<30s}    {}'``.
        
        Returns
        -------
        str
            A report of the available examples in the examples list.
        """
        if not self.examples:
            return 'No examples available'
        if header:
            report_lines = [formatter.format('ID','DBID','Name','Title')+'\n']
        else:
            report_lines = []
        for i, example in enumerate(self.examples):
            report_lines.append(example.report_line(formatter=formatter)+'\n')
        return ''.join(report_lines)

    def delete_example(self, example_id: int):
        """
        Delete an example from the examples list by its ID and returns the instance.

        Parameters
        ----------
        example_id : int
            The example ID of the example to delete.

        Returns
        -------
        Example
            The deleted example instance.

        Raises
        ------
        IndexError
            If the index is out of range for the examples list.
        FileNotFoundError
            If the example file does not exist in the specified path.
        """

        example = self.examples.get_example_by_example_id(example_id)

        if not example:
            raise IndexError(f'Example ID {example_id} is out of range for examples list of length {len(self.examples)}')

        self.examples.remove(example)  # remove the example from the list
        example_folder_path = os.path.join(self.path, example.rootfolderpath)
        if os.path.isdir(example_folder_path):
            logger.debug(f'Deleting example folder "{example_folder_path}"')
            shutil.rmtree(example_folder_path)
        else:
            raise FileNotFoundError(f'Example folder "{example_folder_path}" does not exist')
        if self.sphinx_example_manager:
            self.sphinx_example_manager.delete_example(example)
        logger.info(f'Deleted example {example_id}: {example.shortname}')
        return example

    def checkin_example(self, example: Example, overwrite: bool = False, source_yaml_path=None):
        """
        Check in an Example instance by copying its YAML file and companion files to the appropriate example folder, which is created if it doesn't already exist.  This will overwrite the existing files.  If any file referenced by the example does not exist in the current working directory, a warning is logged but no action taken.

        Parameters
        ----------
        example : Example
            The Example instance defining the destination folder and files to copy.
        overwrite : bool, optional
            If True, overwrite existing files in the example folder. Default is False.
        """
        example_folder = self.examplefolderpath(example)
        example_inputs_subfolder = self.inputspath(example)
        example_aux_subfolder = self.auxpath(example)
        example_outputs_subfolder = self.outputspath(example)
        # the yaml source is either an explicit path (add_example may be given a path outside the
        # CWD) or, by the documented convention, <shortname>.yaml in the CWD
        user_yaml_file_path = Path(source_yaml_path) if source_yaml_path else Path(example.shortname + '.yaml')
        if not example_folder.is_dir(): # we are checking in a new example
            logger.debug(f'Creating example folder "{example_folder}"')
            example_folder.mkdir()
            example_inputs_subfolder.mkdir()
            example_outputs_subfolder.mkdir()
            if not user_yaml_file_path.is_file():
                raise FileNotFoundError(f'Example YAML file {user_yaml_file_path.name} does not exist in your current working directory {os.getcwd()}')
            shutil.copy(user_yaml_file_path, example_inputs_subfolder)
            # auxiliary inputs go in <inputs>/aux/ so the inputs dir holds only the main script
            if example.auxiliary_inputs:
                example_aux_subfolder.mkdir(exist_ok=True)
            for f in example.auxiliary_inputs:
                if os.path.isfile(f):
                    shutil.copy(f, example_aux_subfolder)
                else:
                    logger.warning(f'Declared auxiliary input file {f} does not exist in {os.getcwd()}')
            for f in example.outputs:
                if os.path.isfile(f):
                    shutil.copy(f, example_outputs_subfolder)
                else:
                    logger.warning(f'Declared output file {f} does not exist in {os.getcwd()}')
        else:
            existing_yaml_file_path = self.scriptpath(example)
            if overwrite and user_yaml_file_path.is_file():
                shutil.copy(user_yaml_file_path, example_inputs_subfolder)
            if example.auxiliary_inputs:
                example_aux_subfolder.mkdir(exist_ok=True)
            for f in example.auxiliary_inputs:
                existing_aux_path = example_aux_subfolder / f
                if overwrite and existing_aux_path.is_file():
                    os.remove(existing_aux_path)
                    shutil.copy(f, example_aux_subfolder)
                elif not existing_aux_path.exists():
                    shutil.copy(f, example_aux_subfolder)
            for f in example.outputs:
                existing_output_path = example_outputs_subfolder / f
                if overwrite and existing_output_path.is_file():
                    os.remove(existing_output_path)
                    shutil.copy(f, example_outputs_subfolder)
                elif not existing_output_path.exists():
                    shutil.copy(f, example_outputs_subfolder)

    def append_example(self, example_id: int, scriptname: str, title: str = '', db_id: str = '', author_name: str = '', author_email: str = '', auxiliary_inputs: list = [], outputs: list = []):
        """
        Create a new Example from keyword arguments and add it to the examples list.
        
        Parameters
        ----------
        example_id : int
            The unique integer ID of the example.
        scriptname : str
            The name of the example script file to insert. This should be a valid file path since a new Example is created.
        title : str
            A title of the example; if not provided, it is extracted from the script.
        db_id : str
            The structure/sequence database ID associated with the example.
        author_name : str
            The name of the author of the example.
        author_email : str
            The email of the author of the example.
        auxiliary_inputs: list[str]
            A list of auxiliary input files associated with the example.
        outputs: list[str]
            A list of output files associated with the example.

        Returns
        -------
        Example:
            The newly created Example object.

        Raises
        ------
        FileNotFoundError
            If the example scriptfile does not exist in the CWD.
        """

        if not os.path.isfile(scriptname):
            raise FileNotFoundError(f'Example scriptfile {scriptname} does not exist in the CWD.')

        # Honor the docstring: a title or database ID not given is taken from the script.  Without
        # this the generated docs stub read "Example 29: " and "PDB ID  <...>" -- every add.
        if not title or not db_id:
            implied_title, implied_db_id = Example._get_implied_metadata(scriptname)
            title = title or implied_title
            db_id = db_id or implied_db_id

        new_example = Example(
            example_id=example_id,
            # shortname is a bare identifier (no directory, no extension); the toctree entry and
            # resource folder are keyed on it, so a path here would corrupt both (a real bug when
            # add is given a full path rather than a CWD-relative <name>.yaml)
            shortname=os.path.splitext(os.path.basename(scriptname))[0],
            title=title,
            db_id=db_id,
            author_name=author_name,
            author_email=author_email,
            auxiliary_inputs=auxiliary_inputs,
            outputs=outputs
        )
        # copy the YAML (and companion files) into the example folder; pass the original scriptname
        # so a path outside the CWD still resolves
        self.checkin_example(new_example, source_yaml_path=scriptname)
        self.examples.append(new_example)
        if self.sphinx_example_manager:
            self.sphinx_example_manager.append_example(new_example)
        logger.info(f'Added new example {new_example.example_id}: {new_example.shortname}')
        return new_example

    def update_example(self, example_id: int, shortname: str = '', title: str = '', db_id: str = '', author_name: str = '', author_email: str = '', auxiliary_inputs: list = [], outputs: list = [], skip_sphinx: bool = False):
        """
        Update an existing example in the examples list by its unique index.

        Parameters
        ----------
        example_id : int
            The unique ID of the example to update.
        shortname : str
            The short name of the example to update (without extension).
        title : str
            A title of the example; overrides value of 'title' in the <name>.yaml if it exists.
        db_id : str
            The PDB ID (or UniProt accession, for an AlphaFold model) associated with the example; overrides value of 'id' or 'alphafold' in the <name>.yaml if it exists.
        author_name : str
            The name of the author of the example; overrides the name in the # Author line of <name>.yaml if it exists.
        author_email : str
            The email of the author of the example; overrides the email in the # Author line of <name>.yaml if it exists.
        auxiliary_inputs : list, optional
            Auxiliary input files to add to the example's inputs.
        outputs : list, optional
            Output files to add to the example.
        skip_sphinx : bool, optional
            If True, skip updating the Sphinx documentation for this example.

        Returns
        -------
        Example or None
            The updated Example object if the update was successful, or None if the example was not found.

        Raises
        ------

        FileNotFoundError
            If the example file does not exist at the specified path.
        """
        current_example: Example = self.examples.get_example_by_example_id(example_id)
        if not current_example:
            logger.warning(f'No example found with ID {example_id}')
            return None
        if shortname:
            user_script = Path(f'{shortname}.yaml')  # in cwd
            if user_script.is_file():
                # user is providing a new script for this example
                self.scriptpath(current_example).unlink()  # remove the old script
                shutil.copy(user_script, self.inputspath(current_example))
                user_implied_title, user_implied_db_id = Example._get_implied_metadata(user_script)
                current_example.title = user_implied_title
                current_example.db_id = user_implied_db_id
            else:
                # user is not providing a new script, they just want to change the shortname
                self.scriptpath(current_example).rename(self.inputspath(current_example) / f'{shortname}.yaml')
            current_example.shortname = shortname

        if title:
            current_example.title = title
        if db_id:
            current_example.db_id = db_id
        if author_name:
            current_example.author_name = author_name
        if author_email:
            current_example.author_email = author_email
        # Old files are removed from the example's own folders, never by bare name -- that
        # resolved against the CWD and deleted the user's working copies instead.  New
        # auxiliary inputs go in <inputs>/aux/, as checkin_example puts them: a second *.yaml
        # directly in <inputs>/ makes the scanner drop the whole example.
        if auxiliary_inputs:
            aux_folder = self.auxpath(current_example)
            if current_example.auxiliary_inputs is not None:
                for f in current_example.auxiliary_inputs:
                    (aux_folder / Path(f).name).unlink(missing_ok=True)  # remove old auxiliary inputs
            current_example.auxiliary_inputs = auxiliary_inputs
            aux_folder.mkdir(exist_ok=True)
            for f in auxiliary_inputs:
                if os.path.isfile(f):
                    shutil.copy(f, aux_folder)
        if outputs:
            if current_example.outputs is not None:
                for f in current_example.outputs:
                    (self.outputspath(current_example) / Path(f).name).unlink(missing_ok=True)
            current_example.outputs = outputs
            for f in outputs:
                if os.path.isfile(f):
                    shutil.copy(f, self.outputspath(current_example))
        if self.sphinx_example_manager and not skip_sphinx:
            self.sphinx_example_manager.update_example(example_id, current_example)
        logger.info(f'Updated example {example_id}: {current_example.shortname}')
        return current_example

    def rename_example(self, example_id: int, new_shortname: str):
        """
        Rename an example in the examples list by its ID.

        Parameters
        ----------
        index : int
            The ID of the example to rename.
        new_shortname : str
            The new short name for the example.

        Returns
        -------
        Example
            The renamed Example object.

        """
        return self.update_example(example_id, shortname=new_shortname)  # use update_example to handle renaming logic

    def set_example_author(self, example_id: int, author_name: str, author_email: str):
        """
        Set the author information for an example in the examples list by its ID.

        Parameters
        ----------
        example_id : int
            The ID of the example to set the author for.
        author_name : str
            The name of the author.
        author_email : str
            The email address of the author.

        Returns
        -------
        Example
            The updated Example object with the new author information.
        """
        return self.update_example(example_id, author_name=author_name, author_email=author_email)

    def clone(self, newpath: str | Path) -> 'ExampleManager':
        """
        Spawn a new ExampleManager instance rooted at a directory different from the current ExampleManager's path (newpath).  The new ExampleManager instance will contain copies of all examples in the current ExampleManager's examples list.

        Parameters
        ----------
        subpath : str or Path
            The subdirectory path relative to the current ExampleManager's path.

        Returns
        -------
        ExampleManager
            A new ExampleManager instance rooted at the specified subdirectory.
        """
        new_manager = ExampleManager(examples_path=newpath, docs_source_path=None)
        for example in self.examples:
            new_manager.copy_from(self, example)
        return new_manager

    def copy_from(self, other: 'ExampleManager', example: Example):
        """
        Copy an example from another ExampleManager instance to this instance.

        Parameters
        ----------
        other : ExampleManager
            The other ExampleManager instance to copy the example from.
        example : Example
            The Example instance to copy.
        overwrite : bool, optional
            If True, overwrite existing files in the example folder. Default is False.
        """
        current_ids = [ex.example_id for ex in self.examples.data]
        if example.example_id in current_ids:
            raise ValueError(f'Example ID {example.example_id} already exists in the destination ExampleManager')
        source_example_folder = other.examplefolderpath(example)
        dest_example_folder = self.examplefolderpath(example)
        shutil.copytree(source_example_folder, dest_example_folder, dirs_exist_ok=True)
        # create the outputs subfolder regardless of whether there are any outputs to copy
        dest_outputs_path = self.outputspath(example)
        dest_outputs_path.mkdir(parents=True, exist_ok=True)
        if example.outputs:
            source_outputs_path = other.outputspath(example)
            for output_file in example.outputs:
                source_file_path = source_outputs_path / output_file
                if source_file_path.is_file():
                    shutil.copy(source_file_path, dest_outputs_path)
                else:
                    logger.warning(f'Output file {output_file} does not exist in source ExampleManager; skipping copy')
        self.examples.append(example)