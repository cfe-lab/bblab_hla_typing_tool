const intervalTime = 60000;  // refresh once per minute
const seqWidth = 60;
const seqBlockSize = 10;

let refreshTimer = null;
let batchMode = false;
let resultsBlob = null;
let resultsURL = null;

const hlaSocket = new WebSocket(
	`ws://${window.location.host}/ws/hla/`
);


const defaultMessageToUser = (
	"An unexpected error occurred during processing.  Please reload the " +
	"page and try again.  If this problem persists, contact the website " +
	"administrator."
)
function showFailure(message_to_user = defaultMessageToUser) {
	// Don't clear anything that's already showing, but disable all inputs,
	// stop the auto-refreshing, and inform the user of the failure.
	if (refreshTimer) {
		clearInterval(refreshTimer);
	}
	disableTabs();
	disableInputs();
	disableCancelButton();
	hideNewAnalysisButton();

	const submitStatusDisplay = document.getElementById("submit_status");
	submitStatusDisplay.innerHTML = message_to_user;
}


// Suggested by Google AI (ew):
hlaSocket.addEventListener(
	"close",
	function(event) {
	    console.log(`Connection closed. Code: ${event.code}, Reason: ${event.reason}`);
		// Common Codes:
		// 1006 = Abnormal closure (Handshake failed or Python crashed)
		// 4000+ = App-specific custom closures

		showFailure(
			"A display error unexpectedly occurred (running analyses should " +
			"not be affected).  Please reload the page."
		)
	}
)


hlaSocket.addEventListener(
	"message",
	function(e) {
		const messageData = JSON.parse(e.data);
		const jobStatus = messageData["status"];
		const submitStatusDisplay = document.getElementById("submit_status");
		const jobStatusDisplay = document.getElementById("job_status");
		if (jobStatus == "no run found") {
			enableInputs();
		} else if (jobStatus == "run still in progress") {
			disableInputs();
			jobStatusDisplay.innerHTML = (
				"Already processing; cancel this run if you wish to " +
				"discard the current analysis and start another."
			);
			enableCancelButton();
		} else if (jobStatus == "starting job") {
			disableInputs();
			enableCancelButton();
			submitStatusDisplay.innerHTML = "Starting analysis....";
		} else if (jobStatus == "run cancelled") {
			submitStatusDisplay.innerHTML = "Analysis cancelled.";
			disableCancelButton();
			showNewAnalysisButton();
		} else if (jobStatus == "single sequence input error") {
			if (refreshTimer) {
				clearInterval(refreshTimer);
			}
			submitStatusDisplay.innerHTML = (
				`${messageData["type"]}  Check your inputs and resubmit your data.`
			);
			enableInputs();
			disableCancelButton();
		} else if (jobStatus == "job started") {
			disableInputs();
			enableCancelButton();
			jobStatusDisplay.innerHTML = "Analyzing....";
		} else if (
			jobStatus == "single sequence interpretation running"
			|| jobStatus == "single sequence interpretation complete"
			|| jobStatus == "single sequence interpretation no matching standards"
			|| jobStatus == "single sequence interpretation failed"
			|| jobStatus == "batch interpretation running"
			|| jobStatus == "batch interpretation complete"
			|| jobStatus == "run failed"
		) {
			if (refreshTimer) {
				clearInterval(refreshTimer);
			}
			if (
				jobStatus == "single sequence interpretation running"
				|| jobStatus == "batch interpretation running"
			) {
				refreshTimer = setInterval(refreshAnalysis, intervalTime);
			}

			refreshAnalysis();
		}
	}
);

/* ----
The tabs at the top of the page:
---- */

function switchMode(mode) {
	const batchTab = document.getElementById("batch_tab");
	const singleTab = document.getElementById("single_tab");
	const batchModeSpan = document.getElementById("batch_mode");
	const singleModeSpan = document.getElementById("single_mode");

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

function switchBatch() {
	switchMode("batch");
}

function switchSingle() {
	switchMode("single");
}

const batchTab = document.getElementById("batch_tab");
batchTab.addEventListener("click", switchBatch);

const singleTab = document.getElementById("single_tab");
singleTab.addEventListener("click", switchSingle);

function enableTabs() {
	batchTab.addEventListener("click", switchBatch);
	singleTab.addEventListener("click", switchSingle);

	var selectedTab = batchTab;
	var unselectedTab = singleTab;
	if (singleTab.className == "tab_selected_disabled") {
		selectedTab = singleTab;
		unselectedTab = batchTab;
	}
	selectedTab.className = "tab_selected";
	unselectedTab.className = "";
}

function disableTabs() {
	batchTab.removeEventListener("click", switchBatch);
	singleTab.removeEventListener("click", switchSingle);

	var selectedTab = batchTab;
	var unselectedTab = singleTab;
	if (singleTab.className == "tab_selected") {
		selectedTab = singleTab;
		unselectedTab = batchTab;
	}
	selectedTab.className = "tab_selected_disabled";
	unselectedTab.className = "tab_disabled";
}

// Disable these tabs on the first load of the page:
disableTabs();

/* ----
The form inputs:
---- */

function disableInputs() {
	const container = document.getElementById("submit_form");
	const inputWidgets = container.querySelectorAll("input, select, button, textarea");
	for (const inputWidget of inputWidgets) {
		inputWidget.disabled = true;
	}
	disableTabs();
}

function enableInputs() {
	const container = document.getElementById("submit_form");
	const inputWidgets = container.querySelectorAll("input, select, button, textarea");
	for (const inputWidget of inputWidgets) {
		inputWidget.disabled = false;
	}
	enableTabs();
}

/* ----
The submit, cancel, and "new analysis" buttons:
---- */

function submitJob() {
	if (!validateForm()) { return false; }
	clearMessages();
	clearDownload();

	// Freeze the inputs so the user knows they can't tamper with anything now.
	disableInputs();

	const statusDisplay = document.getElementById("submit_status");
	statusDisplay.innerHTML = "Submitting data for analysis....";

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

	hlaSocket.send(JSON.stringify(jobInstructions));
	// Set a timer to refresh results in case we don't hear back from the
	// socket.
	refreshTimer = setInterval(refreshAnalysis, intervalTime);
}

const submitButton = document.getElementById("submit");
submitButton.addEventListener("click", submitJob);


function cancelJob() {
	const jobInstructions = {
		"instruction": "cancel",
		"hla_allele_list_key": null,
		"locus": null,
		"mismatch_tolerance": null,
		"input_fasta": null
	};
	hlaSocket.send(JSON.stringify(jobInstructions));
}

const cancelButton = document.getElementById("cancel");
cancelButton.addEventListener("click", cancelJob);

function enableCancelButton() {
	cancelButton.disabled = false;
}
function disableCancelButton() {
	cancelButton.disabled = true;
}

function newAnalysis() {
	if (refreshTimer) {
		clearInterval(refreshTimer);
	}
	clearMessages();
	clearDownload();
	resetForm();
	enableInputs();
	hideNewAnalysisButton();
}

const newAnalysisButton = document.getElementById("new_analysis");
newAnalysisButton.addEventListener("click", newAnalysis);

function showNewAnalysisButton() {
	newAnalysisButton.className = "";
	newAnalysisButton.disabled = false;
}
function hideNewAnalysisButton() {
	newAnalysisButton.className = "hidden";
	newAnalysisButton.disabled = true;
}


/* ----
The "refresh analysis" functionality:
---- */

async function refreshBatchAnalysis(batchAnalysisData) {
	const statusDisplay = document.getElementById("job_status");
	const completed = [];
	const running = [];
	const failed = [];
	const noMatchingStandards = [];
	const pending = [];

	const batchInterpretationsDiv = document.getElementById("batch_interpretation");
	const ssInterpretationsDiv = document.getElementById("single_sequence_interpretation");
	batchInterpretationsDiv.className = "";
	ssInterpretationsDiv.className = "hidden";

	let batchCompleted = true;
	let batchNonTrivial = false;
	for (const interp of batchAnalysisData["interpretations"]) {
		switch (interp["status"]) {
			case "COMPLETE":
				completed.push(interp);
				batchNonTrivial = true;
				break;
			case "FAILED":
				failed.push(interp);
				break;
			case "NO_MATCHING_STANDARDS":
				noMatchingStandards.push(interp);
				break;
			case "RUNNING":
				running.push(interp);
				batchCompleted = false;
				break;
			case "PENDING":
				pending.push(interp);
				batchCompleted = false;
				break;
		}
	}

	displayBatchInterpretations(completed, running, pending);
	displayBatchErrors(
		batchAnalysisData["unmatched_exon2s"],
		batchAnalysisData["unmatched_exon3s"],
		batchAnalysisData["bad_length_samples"],
		batchAnalysisData["samples_with_invalid_bases"],
		noMatchingStandards
	);

	var statusMessage = `Analysis running (last updated ${new Date(Date.now())})....`;
	if (batchAnalysisData["failed"]) {

	}
	if (batchCompleted) {
		statusMessage = "Analysis completed.";
		if (batchNonTrivial) {
			await showDownload(batchAnalysisData["id"]);
		}
		disableCancelButton();
		showNewAnalysisButton();
	} else {
		enableCancelButton();
		hideNewAnalysisButton();
	}
	statusDisplay.innerHTML = statusMessage;
}

async function refreshSingleSequenceAnalysis(ssAnalysisData) {
	const statusDisplay = document.getElementById("job_status");
	const errorsDiv = document.getElementById("errors");
	const errorsEntriesDiv = document.getElementById("error_entries");
	const matchingAllelePairsDiv = document.getElementById(
		"matching_allele_pairs"
	);

	const batchInterpretationsDiv = document.getElementById("batch_interpretation");
	const ssInterpretationsDiv = document.getElementById("single_sequence_interpretation");
	batchInterpretationsDiv.className = "hidden";
	ssInterpretationsDiv.className = "";

	let errorOccurred = false;
	// We have backend validation that prevents this code from being reached now.
	// if (ssAnalysisData["interpretations"].length == 0) {
	// 	let failureModeMessage = "";
	// 	if (ssAnalysisData["bad_length_samples"].length > 0) {
	// 		failureModeMessage = "Sequence has incorrect length."
	// 	} else if (ssAnalysisData["samples_with_invalid_bases"].length > 0) {
	// 		failureModeMessage = "Sequence contains invalid bases."
	// 	} else if (
	// 		ssAnalysisData["unmatched_exon2s"].length > 0
	// 		|| ssAnalysisData["unmatched_exon3s"].length > 0
	// 	) {
	// 		failureModeMessage = "Could not process an unmatched exon sequence."
	// 	}
	// 	errorsEntriesDiv.appendChild(
	// 		buildTextElement(failureModeMessage)
	// 	);
	// 	errorOccurred = true;
	// 	errorsDiv.className = "";
	// 	statusDisplay.innerHTML = "Could not analyze the sequence."
	// 	disableCancelButton();
	// 	showNewAnalysisButton();
	// 	return;
	// }

	// Having reached here, we know there's exactly one interpretation.
	const interp = ssAnalysisData["interpretations"][0];

	let analysisStarted = true;
	let analysisCompleted = false;
	if (interp["status"] == "FAILED") {
		errorsEntriesDiv.appendChild(
			buildTextElement(
				"Error: could not analyze sequence."
			)
		);
		errorOccurred = true;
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
		analysisStarted = false;
	} else {
		for (const match of interp["combined_matches"]) {
			matchingAllelePairsDiv.appendChild(
				buildMatchElement(
					match["matches"].map((x) => [x["allele_1"], x["allele_2"]]),
					match["mismatches"],
					interp["exon2"],
					interp["intron"],
					interp["exon3"]
				)
			);
		}
		if (interp["status"] == "COMPLETE") {
			analysisCompleted = true;
		}  // otherwise it's still running
	}

	if (errorOccurred) {
		errorsDiv.className = "";
	} else {
		errorsDiv.className = "hidden";
	}

	var statusMessage = `Waiting to start (last updated ${new Date(Date.now())})....`;
	if (analysisCompleted) {
		statusMessage = "Analysis complete.";
		if (interp["status"] == "COMPLETE") {
			await showDownload(ssAnalysisData["id"]);
		}
		disableCancelButton();
		showNewAnalysisButton();
	} else {
		enableCancelButton()
		hideNewAnalysisButton();
		if (analysisStarted) {
			statusMessage = `Analysis in progress (last updated ${new Date(Date.now())}).`;
		}
	}
	statusDisplay.innerHTML = statusMessage;
}


// "State" variables to help us keep the refreshing of results sane.
let refreshInProgress = false;
let newProgressReported = false;

async function refreshAnalysis() {
	if (refreshInProgress) {
		newProgressReported = true;
		return;
	}

	// Claim the "lock":
	refreshInProgress = true;

	try {
		disableInputs();
		const jobDiv = document.getElementById("job");
		jobDiv.className = "";

		do {
			newProgressReported = false;
			response = await fetch("runs/");  // returns a list with exactly one entry
			runDataList = await response.json();
			const runData = runDataList[0];
			clearMessages(hideJobsDisplay = false);
			if (runData["mode"] == "batch") {
				await refreshBatchAnalysis(runData);
			} else {
				await refreshSingleSequenceAnalysis(runData);
			}
		} while (newProgressReported);
	} finally {
		refreshInProgress = false;
	}
}

/* ----
Helper functions:
---- */

function displayBatchInterpretations(
	completed,
	running,
	pending
) {
	const resultsDiv = document.getElementById("result_entries");
	const currentlyRunningDiv = document.getElementById("currently_running");
	const currentlyRunningEntriesDiv = document.getElementById("currently_running_entries");
	const pendingDiv = document.getElementById("pending");
	const pendingEntriesDiv = document.getElementById("pending_entries");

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
				ci.exon3,
				ci.start_time,
				ci.end_time
			)
		);
	}

	if (running.length > 0) {
		currentlyRunningDiv.className = "";
		const runningJobElements = [];
		for (const ri of running) {
			runningJobElements.push(`${ri.name} (started ${ri.start_time})`);
		}
		currentlyRunningEntriesDiv.appendChild(buildList(runningJobElements));
	} else {
		currentlyRunningDiv.className = "hidden";
	}

	if (pending.length > 0) {
		pendingDiv.className = "";
		const pendingJobElements = [];
		for (const pending_interp of pending) {
			pendingJobElements.push(pending_interp.name);
		}
		pendingEntriesDiv.appendChild(buildList(pendingJobElements));
	} else {
		pendingDiv.className = "hidden";
	}
}

function displayBatchErrors(
	unmatchedExon2s,
	unmatchedExon3s,
	badLengthSamples,
	samplesWithInvalidBases,
	noMatchingStandards
) {
	const errorsDiv = document.getElementById("errors");
	const errorsEntriesDiv = document.getElementById("error_entries");

	let errorOccurred = false;
	for (const unmatchedExon2 of unmatchedExon2s) {
		errorsEntriesDiv.appendChild(
			buildTextElement(
				`No matching exon 3 found for ${unmatchedExon2.name}.`,
				"unmatched_exon2"
			)
		);
		errorOccurred = true;
	}
	for (const unmatchedExon3 of unmatchedExon3s) {
		errorsEntriesDiv.appendChild(
			buildTextElement(
				`No matching exon 2 found for ${unmatchedExon3.name}.`,
				"unmatched_exon3"
			)
		);
		errorOccurred = true;
	}
	for (const bls of badLengthSamples) {
		const blsMessage = (
			`Sequence ${bls.name} is the wrong length ` +
			`(${bls.sequence_length} bp).  Check that the ` +
			"correct locus is selected for interpretation."
		);
		errorsEntriesDiv.appendChild(buildTextElement(blsMessage, "bad_length"));
		errorOccurred = true;
	}
	for (const ib of samplesWithInvalidBases) {
		const ibMessage = (
			`Sequence ${ib.name} has invalid characters.`
		);
		errorsEntriesDiv.appendChild(buildTextElement(ibMessage, "invalid_bases"));
		errorOccurred = true;
	}
	for (const nmsi of noMatchingStandards) {
		const nmsMessage = (
			`No matches found for sequence ${nmsi.name} below `
			+ "specified threshold.  Please check the locus, "
			+ "orientation, and/or increase number of "
			+ "mismatches."
		);
		errorsEntriesDiv.appendChild(buildTextElement(nmsMessage, "no_matching_standards"));
		errorOccurred = true;
	}

	if (errorOccurred) {
		errorsDiv.className = "";
	} else {
		errorsDiv.className = "hidden";
	}
}

function buildMatchElement(
	allele_pairs,
	mismatches,  // maps index -> {index, sequence_base, standard_base}
	exon2,
	intron,
	exon3
) {
	const div = document.createElement("div");
	div.className = "matching_allele_pair";

	const pairNames = allele_pairs.map((x) => `${x[0]} - ${x[1]}`).join("|")

	const numMismatches = Object.keys(mismatches).length;

	addField(div, "Classification: ", pairNames);
	addField(div, "Mismatches: ", numMismatches);

	let mismatch_positions_zero_indexed = [];
	if (numMismatches > 0) {
		let mismatchListEntries = [];
		let mismatchIndices = Object.keys(mismatches);
		mismatchIndices.sort();
		for (const mismatchIdx of mismatchIndices) {
			const currMismatch = mismatches[mismatchIdx];
			mismatchListEntries.push(
				`${mismatchIdx}:${currMismatch.sequence_base}->${currMismatch.standard_base}`
			);
			mismatch_positions_zero_indexed.push(mismatchIdx - 1);
		}
		div.appendChild(buildList(mismatchListEntries));
	}

	displaySeq(div, exon2, intron, exon3, mismatch_positions_zero_indexed);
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

	clearMessages();
}

const resetButton = document.getElementById("reset");
resetButton.addEventListener("click", resetForm);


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
	const inputType = document.getElementById("input_type");
	if (locus == "A") {
		inputTypeChooser.className = "hidden";
		inputType.value = "single";
		toggleInputType("single");
	} else {
		inputTypeChooser.className = "";
	}
}

const locusSelect = document.getElementById("locus");
locusSelect.addEventListener("change", toggleOptions);


function toggleInputType(inputType) {
	const single = document.getElementById("single_mode_single");
	const linked = document.getElementById("single_mode_linked");

	if (inputType == "linked") {
		linked.className = "";
		single.className = "hidden";
	} else {
		single.className = "";
		linked.className = "hidden";
	}
}

function toggleInputTypeListener(changeEvent) {
	toggleInputType(changeEvent.target.value);
}

const inputTypeChooser = document.getElementById("input_type");
inputTypeChooser.addEventListener("change", toggleInputTypeListener);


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

function clearMessages(hideJobsDisplay = true) {
	document.getElementById("job_status").innerHTML = "";
	document.getElementById("submit_status").innerHTML = "";
	var divids = new Array(
		"result_entries",
		"currently_running_entries",
		"pending_entries",
		"error_entries",
		"matching_allele_pairs",
		"form_errors"
	);
	for (const divid of divids) {
		var div = document.getElementById(divid);
		while (div.hasChildNodes()) {
			div.removeChild(div.firstChild);
		}
	}
	if (hideJobsDisplay) {
		document.getElementById("job").className = "hidden";
	}
}

async function showDownload(runID) {
	const getCSVResponse = await fetch(`runs/${runID}/get_csv`);
	const resultJson = await getCSVResponse.json();

	if (!resultJson["completed"]) {
		return;
	}

	// Having reached here, we know the job was complete and we
	// have CSV data to work with.
	resultsBlob = new Blob(
		[resultJson["output_csv"]],
		{type: "text/csv"}
	);
	resultsURL = window.URL.createObjectURL(resultsBlob);

	const downloadLink = document.getElementById("download");
	downloadLink.setAttribute("href", resultsURL);
	downloadLink.className = "";
}

function clearDownload() {
	window.URL.revokeObjectURL(resultsBlob);
	const downloadLink = document.getElementById("download");
	downloadLink.setAttribute("href", "");
	downloadLink.className = "hidden";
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
		div.appendChild(buildList(mismatchStrings));
	}

	const mislist = new Array();
	for (const mm of mismatches) {
		mislist.push(mm["index"] - 1);  // 0-indexed
	}
	displaySeq(div, exon2, intron, exon3, mislist);

	addField(div, "Started: ", start_time);
	addField(div, "Finished: ", end_time);

	return div;
}

function displaySeq(div, exon2, intron, exon3, mismatches) {
	var locus = document.getElementById("locus").value;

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
		if (locus == "A") {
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
