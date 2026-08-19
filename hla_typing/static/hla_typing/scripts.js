var interval = 0;
var done = false;
var error = false;
var seqWidth = 60;
var seqBlockSize = 10;
var batchMode = false;

// This will be embedded into the page by the view:
const sessionKey = JSON.parse(
	document.getElementById('session_key').textContent
)

const hlaSocket = new WebSocket(
	'ws://'
	+ window.location.host
	+ '/ws/hla/'
	+ sessionKey
	+ '/'
);

// In the original:
// stdout -> "results"
// stderr -> "techerror"
// log -> "error"
// details -> "details"
// updates -> think it's for updating alleles

hlaSocket.onmessage = function(e) {
	const messageData = JSON.parse(e.data);
	const jobStatus = messageData["status"];
	const statusDisplay = document.getElementById("status");
	if (jobStatus == "run still in progress") {
		statusDisplay.innerHTML = (
			"Already processing; cancel this run if you wish to " +
			"discard the current analysis and start another."
		);
	} else if (jobStatus == "starting job") {
		statusDisplay.innerHTML = "Starting analysis....";
	} else if (jobStatus == "run cancelled") {
		resetForm();
		statusDisplay.innerHTML = "Analysis cancelled.";
	} else if (jobStatus == "job started") {
		resetForm();
		statusDisplay.innerHTML = "Analyzing....";
	} else if (
		jobStatus == "single sequence interpretation running"
		|| jobStatus == "single sequence interpretation completed"
	) {
		clearMessages();
		retrieveSingleSequenceAnalysis();
	} else if (
		jobStatus == "batch interpretation running"
		|| jobStatus == "batch interpretation completed"
	) {
		clearMessages();
		retrieveBatchAnalysis();
	}
	// FIXME we don't have any "interpretation failed" handling here or in the
	// consumer!
};

window.onunload = function () {
	var request = new XMLHttpRequest();
	request.open("GET", "cleanup.php", false);
	request.send(null);
	return true;
}

function retrieveBatchAnalysis() {
	runDataPromise = fetch(`run/${sessionKey}/`)
	runDataPromise
		.then((response) => response.json())
		.then(
			(runData) => {
				const statusDisplay = document.getElementById("status");

				const completed = [];
				const running = [];
				const failed = [];
				const noMatchingStandards = [];
				const pending = [];
				const unmatchedExon2s = [];
				const unmatchedExon3s = [];
				const badLengthSamples = [];
				const samplesWithInvalidBases = [];

				let batch_completed = true;
				for (const interp of runData["interpretations"]) {
					switch (interp["status"]) {
						case "COMPLETED":
							completed.push(interp);
						case "FAILED":
							failed.push(interp);
						case "NO_MATCHING_STANDARDS":
							noMatchingStandards.push(interp);
						case "RUNNING":
							running.push(interp);
							batch_status = false;
						case "PENDING":
							pending.push(interp);
							batch_status = false;
					}
				}

				updateBatchInterpretations(completed, running, pending);
				updateBatchErrors(
					unmatchedExon2s,
					unmatchedExon3s,
					badLengthSamples,
					samplesWithInvalidBases,
					noMatchingStandards
				);

				let statusMessage = "Analysis completed."
				if (!batch_completed) {
					statusMessage = `Analysis running (last updated ${Date.now()})....`
				}
				statusDisplay.innerHTML = statusMessage;
			}
		)
}

function updateBatchInterpretations(
	completed,
	running,
	pending
) {
	const resultsDiv = document.getElementById("result");
	const currentlyRunningDiv = document.getElementById("currently_running");
	const pendingDiv = document.getElementById("pending");

	for (const ci of completed) {
		resultsDiv.appendChild(
			buildResultElement(
				ci.name,
				ci.alleles_clean,
				ci.alleles_all,
				ci.ambiguous,
				ci.homozygous,
				ci.mismatch_count,
				ci.mismatches,
				ci.exon2,
				ci.intron,
				ci.exon3
			)
		);
	}

	if (running.length > 0) {
		const runningJobElements = [];
		for (const ri of running) {
			runningJobElements.push(
				buildTextElement(
					`${ri.name} (started ${ri.start_time})`,
					"currently_running"
				)
			);
		}
		currentlyRunningDiv.appendChild(buildList(runningJobElements));
	}

	if (pending.length > 0) {
		const pendingJobElements = [];
		for (const pending_interp of pending) {
			runningJobs.push(
				buildTextElement(pending_interp.name, "pending")
			);
		}
		pendingDiv.appendChild(buildList(pendingJobElements));
	}
}

function updateBatchErrors(
	unmatchedExon2s,
	unmatchedExon3s,
	badLengthSamples,
	samplesWithInvalidBases,
	noMatchingStandards
) {
	const errorsDiv = document.getElementById("error");

	for (const unmatchedExon2 of unmatchedExon2s) {
		errorsDiv.appendChild(
			buildTextElement(
				`No matching exon 3 found for ${unmatchedExon2}.`,
				"unmatched_exon2"
			)
		)
	}
	for (const unmatchedExon3 of unmatchedExon3s) {
		errorsDiv.appendChild(
			buildTextElement(
				`No matching exon 2 found for ${unmatchedExon3}.`,
				"unmatched_exon3"
			)
		)
	}
	for (const bls of badLengthSamples) {
		const blsMessage = (
			`Sequence ${bls.name} is the wrong length ` +
			`(${bls.sequence_length} bp).  Check that the ` +
			"correct locus is selected for interpretation."
		)
		errorsDiv.appendChild(buildTextElement(blsMessage, "bad_length"))
	}
	for (const ib of samplesWithInvalidBases) {
		const ibMessage = (
			`Sequence ${ib.name} has invalid characters.`
		)
		errorsDiv.appendChild(buildTextElement(ibMessage, "invalid_bases"))
	}
	for (const nmsi of noMatchingStandards) {
		const nmsMessage = (
			`No matches found for sequence ${nmsi.name} below `
			+ "specified threshold.  Please check the locus, "
			+ "orientation, and/or increase number of "
			+ "mismatches."
		)
		errorsDiv.appendChild(buildTextElement(nmsMessage, "no_matching_standards"));
	}
}

function retrieveSingleSequenceAnalysis() {
	runDataPromise = fetch(`run/${sessionKey}/`)
	runDataPromise
		.then((response) => response.json())
		.then(
			(runData) => {
				const statusDisplay = document.getElementById("status");
				const errorsDiv = document.getElementById("error");
				const matchingAllelePairsDiv = document.getElementById(
					"matching_allele_pairs"
				);
				const interp = runData["interpretations"][0];

				let analysisCompleted = false;
				if (interp["status"] == "FAILED") {
					errorsDiv.appendChild(
						buildTextElement(
							"Error: could not analyze sequence."
						)
					);
					analysisCompleted = true;
				} else if (interp["status"] == "NO_MATCHING_STANDARDS") {
					matchingAllelePairsDiv.appendChild(
						buildTextElement(
							"No matches found for the sequence below the "
							+ "specified threshold.  Please check the locus, "
							+ "orientation, and/or increase number of "
							+ "mismatches."
						)
					);
					analysisCompleted = true;
				} else if (interp["status"] == "PENDING") {
					statusDisplay.innerHTML = (
						`Waiting to start (last updated ${Date.now()})....`
					);
					return;
				} else {
					for (const map of interp["matching_allele_pairs_presentable"]) {
						matchingAllelePairsDiv.appendChild(
							buildMatchingAllelePairElement(
								map["allele_1"],
								map["allele_2"],
								map["mismatches"],
								interp["exon2"],
								interp["intron"],
								interp["exon3"],
								map["found_at"]
							)
						);
					}
					if (interp["status"] == "COMPLETED") {
						analysisCompleted = true;
					}  // otherwise it's still running
				}

				let statusMessage = "Analysis completed."
				if (!analysis_completed) {
					statusMessage = `Analysis running (last updated ${Date.now()})....`
				}
				statusDisplay.innerHTML = statusMessage;
			}
		)
}

function buildMatchingAllelePairElement(
	allele_1,
	allele_2,
	mismatches,  // array of objects mapping index -> {index, sequence_base, standard_base}
	exon2,
	intron,
	exon3,
	found_time
) {
	const div = document.createElement("div");
	div.className = "matching_allele_pair";

	addField(div, "Classification: ", `${allele_1} - ${allele_2}`);
	addField(div, "Mismatches: ", mismatches.length);

	let mismatch_positions_zero_indexed = [];
	if (mismatches.length > 0) {
		let mismatchListEntries = [];
		let mismatchIndices = mismatches.keys();
		mismatchIndices.sort();
		for (const mismatchIdx of mismatchIndices) {
			const currMismatch = mismatches[mismatchIdx];
			mismatchListEntries.push(
				`${mismatchIdx}:${currMismatch.sequence_base}->${currMismatch.standard_base}`
			);
			mismatch_positions_zero_indexed.push(mismatchIdx - 1);
		}
		addList(div, mismatchListEntries);
	}

	displaySeq(div, exon2, intron, exon3, mismatch_positions_zero_indexed);

	addField(div, "Found at: ", found_time);

	return div;
}

function buildTextElement(messageText, className) {
	const textDiv = document.createElement("div");
	textDiv.className = className;
	textDiv.appendChild(document.createTextNode(messageText));
	return textDiv;
}


function removeChildren(node) {
	while (node.hasChildNodes()) {
		node.removeChild(node.firstChild);
	}
}

function resetFile(id) {
	document.getElementById(id).setAttribute("type", "input");
	document.getElementById(id).setAttribute("type", "file");
}

function resetForm() {
	document.getElementById("fasta_text").value = "";
	document.getElementById("fullseq").value = "";
	document.getElementById("exon2").value = "";
	document.getElementById("exon3").value = "";

	resetFile("fasta_file");
	resetFile("fullseq_file");
	resetFile("exon2_file");
	resetFile("exon3_file");

	var request = new XMLHttpRequest();
	// request.open("GET", "cleanup.php", false);

	clearMessages();
}

const resetButton = document.getElementById("reset");
resetButton.addEventListener("click", resetForm);


function switchMode(mode) {
	clearMessages();
	var batchTab = document.getElementById("batch_tab");
	var singleTab = document.getElementById("single_tab");
	var batchModeSpan = document.getElementById("batch_mode");
	var singleModeSpan = document.getElementById("single_mode");
	var submit = document.getElementById("submit");

	if (mode == "batch") {
		batchMode = true;
		batchModeSpan.className = "";
		singleModeSpan.className = "hidden";
		batchTab.className = "tab_selected";
		singleTab.className = "";
	} else if (mode == "single") {
		batchMode = false;
		batchModeSpan.className = "hidden";
		singleModeSpan.className = "";
		batchTab.className = "";
		singleTab.className = "tab_selected";
	}
}

const batchTab = document.getElementById("batch_tab");
batchTab.addEventListener(
	"click",
	function () {switchMode("batch");}
);

const singleTab = document.getElementById("single_tab");
singleTab.addEventListener(
	"click",
	function () {switchMode("single");}
);


function validateMismatches(changeEvent) {
	let value = changeEvent.target.value;
	const errnode = document.getElementById("form_errors");
	if (isNaN(parseInt(value)) || parseInt(value) < 0) {
		errnode.innerHTML = "Threshold must be a positive integer.";
	} else {
		while (errnode.hasChildNodes()) {
			errnode.removeChild(errnode.firstChild);
		}
		errnode.innerHTML = "";
	}
}

const mismatchThresholdInput = document.getElementById("threshold");
mismatchThresholdInput.addEventListener("change", validateMismatches);


function getInput () {
	if (batchMode) {
		return document.getElementById("fasta_text").value.replace(/ /g, '');
	} else {
		var input_type = document.getElementById("input_type").value;
		if (input_type == "single") {
			var short = document.getElementById("fullseq_short").checked;
			var fullseq = document.getElementById("fullseq").value.replace(/ /g, '');
			if (fullseq.indexOf(">") == 0) {
				return fullseq;
			}
			if (short) {
				return ">_short\n" + fullseq;
			} else {
				return ">_\n" + fullseq;
			}
		} else {
			var exon2_short = document.getElementById("exon2_short").checked;
			var input = "";
			var exon2 = document.getElementById("exon2").value.replace(/ /g, '');

			if (exon2.indexOf(">") != 0) {
				if (exon2_short) {
					input += ">_exon2_short\n";
				} else {
					input += ">_exon2\n";
				}
			}
			input += exon2;

			var exon3_short = document.getElementById("exon3_short").checked;
			var exon3 = document.getElementById("exon3").value.replace(/ /g, '');

			if (exon3.indexOf(">") != 0) {
				if (exon3_short) {
					input += "\n>_exon3_short";
				} else {
					input += "\n>_exon3";
				}
			}
			input += "\n";
			input += exon3;
			return input;
		}
	}
}

function toggleOptions (changeEvent) {
	const locus = changeEvent.target.value;
	const inputTypeChooser = document.getElementById("input_type_choice");
	let inputType = document.getElementById("input_type");
	if (locus == "A") {
		inputTypeChooser.className = "hidden";
		inputType.value = "single";
		toggleInputType();
	} else {
		inputTypeChooser.className = "";
	}
}

const locusSelect = document.getElementById("locus");
locusSelect.addEventListener("change", toggleOptions);


function toggleInputType(changeEvent) {
	const type = changeEvent.target.value;
	const single = document.getElementById("single_mode_single");
	const linked = document.getElementById("single_mode_linked");

	if (type == "linked") {
		linked.className = "";
		single.className = "hidden";
	} else {
		single.className = "";
		linked.className = "hidden";
	}
}

const inputTypeChooser = document.getElementById("input_type");
inputTypeChooser.addEventListener("change", toggleInputType);


function validateForm() {
	var errnode = document.getElementById("form_errors");
	while (errnode.hasChildNodes()) {
		errnode.removeChild(errnode.firstChild);
	}

	var nfiles = document.getElementById("fasta_file").files.length;
	var fasta_text = getInput();
	var ptn=/((^|\n)>.*\n([atcgyrwskmdvhbn-]+)(\n[atcgyrwskmdvhbn-]+)*)+/i;
	if (!ptn.test(fasta_text)) {
		var error = "Invalid sequences.";
		var node = document.createTextNode(error);
		errnode.appendChild(node);
		return false;
	}

	return true;
}

function clearMessages() {
	document.getElementById("status").innerHTML="";
	var divids = new Array("result", "error", "tech_error", "detail");
	var headers = new Array("result_header", "error_header", "tech_error_header",
		"detail_header");
	for (var i=0; i<4; ++i) {
		var div = document.getElementById(divids[i]);
		while (div.hasChildNodes()) {
			div.removeChild(div.firstChild);
		}
		var h = document.getElementById(headers[i]);
		h.className = "hidden";
	}
	document.getElementById("download").className = "hidden";
	var errnode = document.getElementById("form_errors");
	while (errnode.hasChildNodes()) {
		errnode.removeChild(errnode.firstChild);
	}
}


// JOB_INSTRUCTION_TYPE = Literal["batch", "single_sequence", "cancel"]
// class HLAJobInstruction(BaseModel):
//     instruction: JOB_INSTRUCTION_TYPE
//     hla_allele_list_key: Optional[int] = None
//     locus: Optional[HLA_LOCUS] = None
//     mismatch_tolerance: Optional[int] = None
//     input_fasta: Optional[str] = None


function sendForm() {
	if (!validateForm()) { return false; }
	clearMessages();
	done = false;
	error = false;

	let mismatch_tolerance = 0;
	if (!batchMode) {
		mismatch_tolerance = document.getElementById("threshold").value;
	}

	const jobInstructions = {
		"instruction": batchMode ? "batch" : "single_sequence",
		"hla_allele_list_key": document.getElementById("allele_list_version").value,
		"locus": document.getElementById("locus").value,
		"mismatch_tolerance": mismatch_tolerance,
		"input_fasta": getInput()
	};

	// FIXME continue from here, this is mid-refactor

	formData.append("fasta_text", getInput());
	formData.append("letter", document.getElementById("locus").value);

	if (!batchMode) {
		formData.append("threshold", document.getElementById("threshold").value);
	} else {
		formData.append("threshold", 0);
	}

	request.open("GET", "cleanup.php", false);

	request.onreadystatechange = function () {
		if (request.readyState == 4 && request.status == 200) {
			document.getElementById("status").innerHTML="processing...";
			var files = request.responseText.split("\n");
			var resultsFile = files[0];
			var detailsFile = files[1];
			var techErrorsFile = files[2];
			var errorsFile = files[3];
			done = false;
			error = false;
			document.getElementById("tech_error").setAttribute("data-lines", 0);
			document.getElementById("error").setAttribute("data-lines", 0);
			document.getElementById("result").setAttribute("data-lines", 0);
			document.getElementById("detail").setAttribute("data-lines", 0);
			document.getElementById("update").setAttribute("data-lines", 0);
			interval = setInterval(function() {
				getAllOutput(resultsFile, detailsFile, errorsFile, techErrorsFile);
			}, 1000);
		}
	}
	request.open("POST", "hla.php", false);
	request.send(formData);
}

const submit = document.getElementById("submit");
submit.addEventListener("click", sendForm);


function getOutput(file, divid, divclass, parseLine, headerid) {
	var request = new XMLHttpRequest();
	request.onreadystatechange = function () {
		if (request.readyState == 4 && request.status == 200) {
			var lines = request.responseText.split("\n");
			var	resdiv = document.getElementById(divid);
			var newlines = lines.length-1;
			var oldlines = resdiv.getAttribute("data-lines");
			for (var i=oldlines; i<newlines; ++i) {
				if (divid == "error" || divid == "tech_error") {
					line = lines[i*1];
				} else {
					line = lines[i*1+2];
				}
				if (line.slice(0, 4) == "Done") {
					done = true;
					document.getElementById("status").innerHTML=line;
					return;
				} else if (line) {
					document.getElementById(headerid).className -= "hidden";
					parseLine(line, resdiv);
					if (divid == "tech_error") {
						done = true;
						error = true;
					}
					var lines = resdiv.getAttribute("data-lines")*1;
					resdiv.setAttribute("data-lines", lines+1);
				}
			}
		}
	}
	request.open("GET", file, true);
	request.send(null);
}

// function getAllOutput(resultsFile, detailsFile, errorsFile, techErrorsFile) {
// 	getOutput(techErrorsFile, "tech_error", "tech_error", parseErrorsLine, "tech_error_header");
// 	getOutput(errorsFile, "error", "error", parseErrorsLine, "error_header");
// 	if (batchMode) {
// 		getOutput(resultsFile, "result", "result", parseResultsLine, "result_header");
// 	} else {
// 		getOutput(detailsFile, "detail", "detail", parseDetailsLine, "detail_header");
// 	}
// 	if (done) {
// 		if (!error) {
// 			clearInterval(interval);
// 			if (batchMode) {
// 				showDownload(resultsFile);
// 			}
// 		} else {
// 			clearInterval(interval);
// 			document.getElementById("status").innerHTML="error";
// 		}
// 	}
// }

function showDownload(resultsFile) {
	var request = new XMLHttpRequest();
	request.open("POST", "stupid.php", false);
	request.send(null);
	document.getElementById("download").setAttribute("href", resultsFile);
	document.getElementById("download").className -= "hidden";
}

function displayFile (files, textareaid) {
	var reader = new FileReader();
	var textarea = document.getElementById(textareaid);
	textarea.value = "";
	reader.onload = function (f) {
		var text = f.target.result;
		textarea.value += text;
	}
	for (var i=0, f; f=files[i]; i++) {
		reader.readAsText(files[i]);
	}
}

const fastaFileChooser = document.getElementById("fasta_file");
const fullSeqFileChooser = document.getElementById("fullseq_file");
const exon2FileChooser = document.getElementById("exon2_file");
const exon3FileChooser = document.getElementById("exon3_file");

fastaFileChooser.addEventListener(
	"change",
	function (changeEvent) {
		displayFile(changeEvent.target.files, "fasta_text");
	}
);
fullSeqFileChooser.addEventListener(
	"change",
	function (changeEvent) {
		displayFile(changeEvent.target.files, "fullseq");
	}
);
exon2FileChooser.addEventListener(
	"change",
	function (changeEvent) {
		displayFile(changeEvent.target.files, "exon2");
	}
);
exon3FileChooser.addEventListener(
	"change",
	function (changeEvent) {
		displayFile(changeEvent.target.files, "exon3");
	}
);

function buildResultElement (
	name,
	classification,
	allAlleles,
	ambiguous,
	homozygous,
	mismatch_count,
	mismatches,
	exon2,
	intron,
	exon3,
	start_time,
	end_time
) {
	const div = document.createElement("div");
	div.className = "result";

	addField(div, "Sample: ", name);
	addField(div, "Classification: ", classification);

	const numAlleles = allAlleles.length;
	addField(div, "Possibilities: ", numAlleles);
	const allelePairStrings = [];
	for (const currAP of allAlleles) {
		allelePairStrings.push(
			`${currAP["allele_1"]} - ${currAP["allele_2"]}`
		);
	}
	div.appendChild(buildList(allelePairStrings));

	addField(div, "Ambiguous: ", ambiguous ? "yes" : "no");
	addField(div, "Homozygous: ", homozygous ? "yes" : "no");
	addField(div, "Mismatches: ", mismatch_count);

	if (mismatches.length > 0) {
		const mismatchStrings = [];
		for (const cm of mismatches) {
			mismatchStrings.push(
				`${cm["index"]}:${cm["observed_base"]}->${cm["expected_bases"].join("/")}`
			);
		}
		div.appendChild(buildList(mismatches));
	}

	const mislist = new Array();
	for (const mm of mismatches) {
		mislist[i] = mm["index"] - 1;  // 0-indexed
	}
	displaySeq(div, exon2, intron, exon3, mislist);

	addField(div, "Started: ", start_time);
	addField(div, "Finished: ", end_time);

	return div;
}

function displaySeq(div, exon2, intron, exon3, mismatches) {
	var letter = document.getElementById("letter").value;

	var seqdiv = document.createElement("div");
	seqdiv.className = "sequence";

	var pos = 1;
	exon2_mismatches = mismatches.filter(function (e) {return e < 270;});
	var start = 0;
	for (var i=0; i<exon2_mismatches.length; ++i) {
		end = exon2_mismatches[i];
		pos = addSeq(exon2.slice(start, end), seqdiv, "exon2", pos);
		pos = addSeq(exon2.charAt(end), seqdiv, "exon2 mismatch", pos);
		start = end+1;
	}
	pos = addSeq(exon2.slice(start), seqdiv, "exon2", pos);
	pos = addSeq(intron, seqdiv, "intron", pos);

	exon3_mismatches = mismatches.filter(function(e) {return e >= 270;});
	var start = 0;
	for (i in exon3_mismatches) {
		end = exon3_mismatches[i]-exon2.length;
		if (letter == "A") {
			end -= intron.length;
		}
		pos = addSeq(exon3.slice(start, end), seqdiv, "exon3", pos);
		pos = addSeq(exon3.charAt(end), seqdiv, "exon3 mismatch", pos);
		start = end+1;
	}
	pos = addSeq(exon3.slice(start), seqdiv, "exon3", pos);
	div.appendChild(seqdiv);
}

function buildList(items) {
	const list = document.createElement("ul");
	for (const item of items) {
		const list_element = document.createElement("li");
		list_element.innerHTML = item;
		list.appendChild(list_element);
	}
	return list;
}

function addField(div, label, value) {
	var newlabel = document.createElement("span");
	newlabel.className = "label";
	newlabel.innerHTML = label;
	div.appendChild(newlabel);
	div.appendChild(document.createTextNode(value));
	div.appendChild(document.createElement("br"));
}

function pad(number, length) {
    var str = '' + number;
    while (str.length < length) {
        str = '0' + str;
    }
    return str;
}

function addSeq(text, div, newclass, pos) {
	var newspan = document.createElement("span");
	newspan.className = newclass;
	for (var i=0; i<text.length; ++i) {
		if (pos % seqWidth == 1) {
			div.appendChild(document.createTextNode(pad(pos, 3) + " "));
		} else if ((pos-1) % seqBlockSize == 0) {
			div.appendChild(newspan);
			div.appendChild(document.createTextNode(" "));
			newspan = document.createElement("span");
			newspan.className = newclass;
		}
		newspan.innerHTML += text.charAt(i);

		if (pos % seqWidth == 0) {
			div.appendChild(newspan);
			div.appendChild(document.createTextNode(" " + pad(pos, 3)));
			div.appendChild(document.createElement("br"));
			newspan = document.createElement("span");
			newspan.className = newclass;
		}

		pos += 1;
	}
	div.appendChild(newspan);
	return pos;
}
